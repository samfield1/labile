// labile_ext.cpp: low-level RDKit bindings for labile, registered via embind into the
// RDKit MinimalLib module (stock API untouched). Everything is JSON strings in and out.
//
// Error convention: every function returns a JSON string; on failure it returns
//   {"error": "<message>"}
// and never throws across the JS boundary. The TS wrapper (app/src/engine/rdkit.ts) turns it into
// a thrown Error.
//
// "RMol" interchange JSON:
//   {atoms: [{z, chg?, rad?, iso?, noImplicit?, nH?, chi?}],
//    bonds: [{i, j, type, st?, sa?}], coords?: [[x,y,z], ...]}
//   type  one of 1, 1.5 (aromatic), 2, 3        (GetBondTypeAsDouble on output)
//   nH    explicit H count (setNumExplicitHs); chi = RDKit ChiralType int;
//   st    = RDKit BondStereo int, sa = [a, b] stereo atoms (both optional, carry SMILES stereo)
// No chemistry decisions are made here (graph building rules and which constraints to add stay in
// TypeScript); the code only mirrors the RDKit calls the Python reference makes.

#include <emscripten/bind.h>

#include <GraphMol/RDKitBase.h>
#include <GraphMol/RWMol.h>
#include <GraphMol/MolOps.h>
#include <GraphMol/Conformer.h>
#include <GraphMol/SmilesParse/SmilesParse.h>
#include <GraphMol/SmilesParse/SmilesWrite.h>
#include <GraphMol/FileParsers/FileParsers.h>
#include <GraphMol/FileParsers/FileWriters.h>
#include <GraphMol/FileParsers/CDXMLParser.h>
#include <GraphMol/ChemTransforms/ChemTransforms.h>
#include <GraphMol/DistGeomHelpers/Embedder.h>
#include <GraphMol/ForceFieldHelpers/MMFF/MMFF.h>
#include <GraphMol/ForceFieldHelpers/MMFF/AtomTyper.h>
#include <GraphMol/ForceFieldHelpers/MMFF/Builder.h>
#include <GraphMol/ForceFieldHelpers/UFF/UFF.h>
#include <GraphMol/ForceFieldHelpers/UFF/Builder.h>
#include <GraphMol/DetermineBonds/DetermineBonds.h>
#include <ForceField/ForceField.h>
#include <ForceField/MMFF/DistanceConstraint.h>
#include <ForceField/MMFF/AngleConstraint.h>
#include <ForceField/UFF/DistanceConstraint.h>
#include <ForceField/UFF/AngleConstraint.h>
#include <RDGeneral/versions.h>
#include <RDGeneral/Invariant.h>

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <map>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

using namespace RDKit;

namespace {

const char *LABILE_EXT_VERSION = "labile-ext 1";

// ---------------------------------------------------------------------------------------------
// minimal JSON (no dependencies)
// ---------------------------------------------------------------------------------------------

struct J {
  enum T { NUL, BOOL, NUM, STR, ARR, OBJ } t = NUL;
  bool b = false;
  double n = 0;
  std::string s;
  std::vector<J> a;
  std::vector<std::pair<std::string, J>> o;

  const J *get(const std::string &k) const {
    if (t != OBJ) return nullptr;
    for (auto &kv : o)
      if (kv.first == k) return &kv.second;
    return nullptr;
  }
  bool has(const std::string &k) const {
    auto *v = get(k);
    return v && v->t != NUL;
  }
  double num(const std::string &k, double d) const {
    auto *v = get(k);
    if (!v) return d;
    if (v->t == NUM) return v->n;
    if (v->t == BOOL) return v->b ? 1 : 0;
    return d;
  }
  int integer(const std::string &k, int d) const {
    return (int)std::llround(num(k, d));
  }
  bool boolean(const std::string &k, bool d) const {
    auto *v = get(k);
    if (!v) return d;
    if (v->t == BOOL) return v->b;
    if (v->t == NUM) return v->n != 0;
    return d;
  }
  std::string str(const std::string &k, const std::string &d) const {
    auto *v = get(k);
    return (v && v->t == STR) ? v->s : d;
  }
};

struct Parser {
  const std::string &s;
  size_t p = 0;
  explicit Parser(const std::string &str) : s(str) {}
  [[noreturn]] void fail(const char *m) const {
    throw std::runtime_error(std::string("bad JSON: ") + m + " at " + std::to_string(p));
  }
  void ws() {
    while (p < s.size() && (s[p] == ' ' || s[p] == '\n' || s[p] == '\t' || s[p] == '\r')) ++p;
  }
  J value() {
    ws();
    if (p >= s.size()) fail("unexpected end");
    char c = s[p];
    J v;
    if (c == '{') {
      v.t = J::OBJ;
      ++p;
      ws();
      if (s[p] == '}') { ++p; return v; }
      while (true) {
        ws();
        J k = value();
        if (k.t != J::STR) fail("object key");
        ws();
        if (s[p++] != ':') fail("expected :");
        J x = value();
        v.o.emplace_back(k.s, std::move(x));
        ws();
        if (s[p] == ',') { ++p; continue; }
        if (s[p] == '}') { ++p; break; }
        fail("expected , or }");
      }
    } else if (c == '[') {
      v.t = J::ARR;
      ++p;
      ws();
      if (s[p] == ']') { ++p; return v; }
      while (true) {
        v.a.push_back(value());
        ws();
        if (s[p] == ',') { ++p; continue; }
        if (s[p] == ']') { ++p; break; }
        fail("expected , or ]");
      }
    } else if (c == '"') {
      v.t = J::STR;
      ++p;
      while (p < s.size() && s[p] != '"') {
        if (s[p] == '\\') {
          ++p;
          char e = s[p];
          switch (e) {
            case 'n': v.s += '\n'; break;
            case 't': v.s += '\t'; break;
            case 'r': v.s += '\r'; break;
            case 'b': v.s += '\b'; break;
            case 'f': v.s += '\f'; break;
            case 'u': {
              unsigned cp = std::strtoul(s.substr(p + 1, 4).c_str(), nullptr, 16);
              p += 4;
              if (cp < 0x80) v.s += (char)cp;
              else if (cp < 0x800) { v.s += (char)(0xC0 | (cp >> 6)); v.s += (char)(0x80 | (cp & 0x3F)); }
              else { v.s += (char)(0xE0 | (cp >> 12)); v.s += (char)(0x80 | ((cp >> 6) & 0x3F)); v.s += (char)(0x80 | (cp & 0x3F)); }
              break;
            }
            default: v.s += e;
          }
          ++p;
        } else {
          v.s += s[p++];
        }
      }
      ++p;
    } else if (s.compare(p, 4, "true") == 0) {
      v.t = J::BOOL; v.b = true; p += 4;
    } else if (s.compare(p, 5, "false") == 0) {
      v.t = J::BOOL; v.b = false; p += 5;
    } else if (s.compare(p, 4, "null") == 0) {
      p += 4;
    } else {
      char *end = nullptr;
      v.t = J::NUM;
      v.n = std::strtod(s.c_str() + p, &end);
      if (end == s.c_str() + p) fail("unexpected token");
      p = end - s.c_str();
    }
    return v;
  }
};

J parseJSON(const std::string &s) {
  if (s.empty()) return J();
  Parser ps(s);
  J v = ps.value();
  return v;
}

void putNum(std::ostringstream &o, double v) {
  if (!std::isfinite(v)) { o << "null"; return; }
  char buf[40];
  std::snprintf(buf, sizeof buf, "%.17g", v);
  o << buf;
}

void putStr(std::ostringstream &o, const std::string &s) {
  o << '"';
  for (unsigned char c : s) {
    switch (c) {
      case '"': o << "\\\""; break;
      case '\\': o << "\\\\"; break;
      case '\n': o << "\\n"; break;
      case '\r': o << "\\r"; break;
      case '\t': o << "\\t"; break;
      default:
        if (c < 0x20) { char b[8]; std::snprintf(b, sizeof b, "\\u%04x", c); o << b; }
        else o << (char)c;
    }
  }
  o << '"';
}

std::string errorJSON(const std::string &msg) {
  std::ostringstream o;
  o << "{\"error\":";
  putStr(o, msg);
  o << "}";
  return o.str();
}

// run f, converting every exception to {"error": ...}
template <class F>
std::string guarded(F f) {
  try {
    return f();
  } catch (const std::exception &e) {
    return errorJSON(e.what());
  } catch (...) {
    return errorJSON("unknown C++ exception");
  }
}

// ---------------------------------------------------------------------------------------------
// RMol <-> RWMol
// ---------------------------------------------------------------------------------------------

Bond::BondType bondTypeFromDouble(double t) {
  if (std::fabs(t - 1.0) < 1e-6) return Bond::SINGLE;
  if (std::fabs(t - 1.5) < 1e-6) return Bond::AROMATIC;
  if (std::fabs(t - 2.0) < 1e-6) return Bond::DOUBLE;
  if (std::fabs(t - 3.0) < 1e-6) return Bond::TRIPLE;
  throw std::runtime_error("unsupported bond type " + std::to_string(t) +
                           " (RMol allows 1, 1.5, 2, 3; round float orders in the caller)");
}

// aromaticFlags: also set the aromatic flag on the atoms of every 1.5 bond (the bond flag is set
// by RWMol::addBond itself). The Python interop code (molecule.to_rdkit, embed._rdkit_graph)
// does not set atom flags, so the default is false (faithful); embedding turns it on because a
// full SanitizeMol needs consistent flags.
std::unique_ptr<RWMol> buildMol(const J &r, bool aromaticFlags, bool withCoords = true) {
  auto *atoms = r.get("atoms");
  if (!atoms || atoms->t != J::ARR) throw std::runtime_error("RMol has no atoms array");
  auto mol = std::make_unique<RWMol>();
  for (auto &ja : atoms->a) {
    int z = ja.integer("z", 0);
    auto *at = new Atom(z);
    if (ja.has("chg")) at->setFormalCharge(ja.integer("chg", 0));
    if (ja.has("rad")) at->setNumRadicalElectrons(ja.integer("rad", 0));
    if (ja.has("iso")) at->setIsotope(ja.integer("iso", 0));
    if (ja.has("nH")) at->setNumExplicitHs(ja.integer("nH", 0));
    if (ja.boolean("noImplicit", false)) at->setNoImplicit(true);
    if (ja.has("chi")) at->setChiralTag((Atom::ChiralType)ja.integer("chi", 0));
    mol->addAtom(at, false, true);
  }
  const unsigned n = mol->getNumAtoms();
  if (auto *bonds = r.get("bonds")) {
    for (auto &jb : bonds->a) {
      int i = jb.integer("i", -1), j = jb.integer("j", -1);
      if (i < 0 || j < 0 || i >= (int)n || j >= (int)n || i == j)
        throw std::runtime_error("bond with bad atom indices");
      auto bt = bondTypeFromDouble(jb.num("type", 1));
      unsigned bi = mol->addBond(i, j, bt) - 1;
      Bond *b = mol->getBondWithIdx(bi);
      if (bt == Bond::AROMATIC && aromaticFlags) {
        b->setIsAromatic(true);
        mol->getAtomWithIdx(i)->setIsAromatic(true);
        mol->getAtomWithIdx(j)->setIsAromatic(true);
      }
    }
    // stereo needs all bonds present (stereo atoms must be bonded to the ends): second pass
    for (auto &jb : bonds->a) {
      if (!jb.has("st") || !jb.has("sa")) continue;
      Bond *b = mol->getBondBetweenAtoms(jb.integer("i", -1), jb.integer("j", -1));
      auto *sa = jb.get("sa");
      if (b && sa->t == J::ARR && sa->a.size() == 2) {
        b->setStereoAtoms((unsigned)sa->a[0].n, (unsigned)sa->a[1].n);
        b->setStereo((Bond::BondStereo)jb.integer("st", 0));
      }
    }
  }
  if (withCoords) {
    if (auto *c = r.get("coords")) {
      if (c->t == J::ARR && !c->a.empty()) {
        if (c->a.size() != n) throw std::runtime_error("coords length != number of atoms");
        auto *conf = new Conformer(n);
        for (unsigned k = 0; k < n; ++k) {
          auto &p = c->a[k].a;
          if (p.size() < 3) throw std::runtime_error("coords entry needs x,y,z");
          conf->setAtomPos(k, RDGeom::Point3D(p[0].n, p[1].n, p[2].n));
        }
        mol->addConformer(conf, true);
      }
    }
  }
  return mol;
}

void putCoords(std::ostringstream &o, const Conformer &conf) {
  o << "[";
  for (unsigned i = 0; i < conf.getNumAtoms(); ++i) {
    auto &p = conf.getAtomPos(i);
    if (i) o << ",";
    o << "[";
    putNum(o, p.x); o << ","; putNum(o, p.y); o << ","; putNum(o, p.z);
    o << "]";
  }
  o << "]";
}

// kekulize: Chem.Kekulize(mol, clearAromaticFlags=False) first. conf: conformer to emit (nullptr
// = none; -2 = first conformer if any).
void putRMol(std::ostringstream &o, ROMol &mol, const Conformer *conf) {
  o << "{\"atoms\":[";
  bool first = true;
  for (auto at : mol.atoms()) {
    if (!first) o << ",";
    first = false;
    o << "{\"z\":" << at->getAtomicNum();
    if (at->getFormalCharge()) o << ",\"chg\":" << at->getFormalCharge();
    if (at->getNumRadicalElectrons()) o << ",\"rad\":" << at->getNumRadicalElectrons();
    if (at->getIsotope()) o << ",\"iso\":" << at->getIsotope();
    if (at->getNoImplicit()) o << ",\"noImplicit\":true";
    if (at->getNumExplicitHs()) o << ",\"nH\":" << at->getNumExplicitHs();
    if (at->getChiralTag() != Atom::CHI_UNSPECIFIED) o << ",\"chi\":" << (int)at->getChiralTag();
    o << "}";
  }
  o << "],\"bonds\":[";
  first = true;
  for (auto b : mol.bonds()) {
    if (!first) o << ",";
    first = false;
    o << "{\"i\":" << b->getBeginAtomIdx() << ",\"j\":" << b->getEndAtomIdx() << ",\"type\":";
    putNum(o, b->getBondTypeAsDouble());
    if (b->getStereo() != Bond::STEREONONE && b->getStereoAtoms().size() == 2) {
      o << ",\"st\":" << (int)b->getStereo() << ",\"sa\":[" << b->getStereoAtoms()[0] << ","
        << b->getStereoAtoms()[1] << "]";
    }
    o << "}";
  }
  o << "]";
  if (conf) {
    o << ",\"coords\":";
    putCoords(o, *conf);
  }
  o << "}";
}

int formalCharge(const ROMol &m) { return MolOps::getFormalCharge(m); }
int numRadicals(const ROMol &m) {
  int r = 0;
  for (auto at : m.atoms()) r += at->getNumRadicalElectrons();
  return r;
}

std::string safeSmiles(const ROMol &m) {
  try {
    return MolToSmiles(m);
  } catch (...) {
    return std::string();
  }
}

void sanitizeOrFallback(RWMol &m, bool fallback) {
  if (!fallback) {
    MolOps::sanitizeMol(m);
    return;
  }
  try {
    MolOps::sanitizeMol(m);
  } catch (...) {
    m.updatePropertyCache(false);
  }
}

// ---------------------------------------------------------------------------------------------
// 1. parse
// ---------------------------------------------------------------------------------------------

void putParsed(std::ostringstream &o, RWMol &m, bool kekulize) {
  if (kekulize) MolOps::Kekulize(m, false);
  const Conformer *conf = m.getNumConformers() ? &m.getConformer() : nullptr;
  bool has3D = conf && conf->is3D();
  o << "{\"mol\":";
  putRMol(o, m, conf);
  o << ",\"has3D\":" << (has3D ? "true" : "false") << ",\"formalCharge\":" << formalCharge(m)
    << ",\"numRadicals\":" << numRadicals(m);
  std::string smi = safeSmiles(m);
  if (!smi.empty()) {
    o << ",\"smiles\":";
    putStr(o, smi);
  }
  o << "}";
}

std::string parseImpl(const std::string &text, const std::string &fmt, const std::string &optsJSON) {
  J opts = parseJSON(optsJSON);
  bool sanitize = opts.boolean("sanitize", true);
  bool kekulize = opts.boolean("kekulize", false);
  // removeHs default: true for SMILES (what Chem.MolFromSmiles does), false for the file formats
  // (the Python loads them with removeHs=False).
  bool removeHs = opts.boolean("removeHs", fmt == "smiles");
  std::unique_ptr<RWMol> m;
  std::ostringstream o;
  if (fmt == "smiles") {
    v2::SmilesParse::SmilesParserParams ps;
    ps.sanitize = sanitize;
    ps.removeHs = removeHs;
    m = v2::SmilesParse::MolFromSmiles(text, ps);
  } else if (fmt == "molblock") {
    m.reset(MolBlockToMol(text, sanitize, removeHs));
  } else if (fmt == "mol2") {
    m.reset(Mol2BlockToMol(text, sanitize, removeHs));
  } else if (fmt == "pdb") {
    m.reset(PDBBlockToMol(text, sanitize, removeHs));
  } else if (fmt == "cdxml") {
    v2::CDXMLParser::CDXMLParserParams cp(sanitize, removeHs, v2::CDXMLParser::CDXMLFormat::Auto);  // as Chem.MolsFromCDXML
    auto mols = v2::CDXMLParser::MolsFromCDXML(text, cp);
    std::vector<std::unique_ptr<RWMol>> keep;
    for (auto &x : mols)
      if (x) keep.push_back(std::move(x));
    if (keep.empty()) throw std::runtime_error("no readable fragment in CDXML");
    // combined molecule, as the Python does with CombineMols (offset 0)
    std::unique_ptr<ROMol> combo(new ROMol(*keep[0]));
    for (size_t k = 1; k < keep.size(); ++k) {
      std::unique_ptr<ROMol> nxt(combineMols(*combo, *keep[k]));
      combo = std::move(nxt);
    }
    RWMol comboRW(*combo);
    o << "{\"fragments\":[";
    for (size_t k = 0; k < keep.size(); ++k) {
      if (k) o << ",";
      putParsed(o, *keep[k], kekulize);
    }
    o << "],\"combined\":";
    putParsed(o, comboRW, kekulize);
    o << "}";
    return o.str();
  } else {
    throw std::runtime_error("unsupported format '" + fmt + "' (smiles|molblock|mol2|pdb|cdxml)");
  }
  if (!m) throw std::runtime_error("RDKit could not read the " + fmt + " input");
  putParsed(o, *m, kekulize);
  return o.str();
}

// ---------------------------------------------------------------------------------------------
// 2. embed
// ---------------------------------------------------------------------------------------------

DGeomHelpers::EmbedParameters embedParams(const std::string &name) {
  if (name == "v3" || name.empty()) return DGeomHelpers::ETKDGv3;
  if (name == "v4") return DGeomHelpers::ETKDGv4;
  if (name == "v2") return DGeomHelpers::ETKDGv2;
  if (name == "srv3") return DGeomHelpers::srETKDGv3;
  if (name == "kdg") return DGeomHelpers::KDG;
  throw std::runtime_error("etkdg must be one of v3|v4|v2|srv3|kdg");
}

std::string embedImpl(const std::string &inJSON, const std::string &optsJSON) {
  J in = parseJSON(inJSON);
  J opts = parseJSON(optsJSON);
  bool sanitize = opts.boolean("sanitize", true);

  std::unique_ptr<RWMol> mol;
  if (in.has("smiles")) {
    // same as Chem.MolFromSmiles(smiles) (sanitize, removeHs): the exact from_smiles/fragment path
    v2::SmilesParse::SmilesParserParams ps;
    ps.sanitize = sanitize;
    mol = v2::SmilesParse::MolFromSmiles(in.str("smiles", ""), ps);
    if (!mol) throw std::runtime_error("RDKit could not parse SMILES");
  } else {
    mol = buildMol(in, /*aromaticFlags=*/true, /*withCoords=*/false);
    if (sanitize) {
      MolOps::sanitizeMol(*mol);
    } else {
      mol->updatePropertyCache(false);
      MolOps::fastFindRings(*mol);
    }
  }
  if (opts.boolean("addHs", true)) MolOps::addHs(*mol);
  if (opts.boolean("dummyToDeuterium", false)) {
    for (auto at : mol->atoms()) {
      if (at->getAtomicNum() == 0) {
        at->setAtomicNum(1);
        at->setIsotope(2);
      }
    }
  }

  auto ps = embedParams(opts.str("etkdg", "v3"));
  ps.randomSeed = opts.integer("randomSeed", -1);
  ps.numThreads = 1;
  int numConfs = opts.integer("numConfs", 1);
  std::string optimize = opts.str("optimize", "mmff");
  int maxIters = opts.integer("maxIters", 200);

  std::vector<int> ids;
  std::vector<std::pair<int, double>> res;
  bool mmffOK = false;
  if (numConfs <= 1) {
    int id = DGeomHelpers::EmbedMolecule(*mol, ps);
    if (id >= 0) ids.push_back(id);
  } else {
    DGeomHelpers::EmbedMultipleConfs(*mol, ids, (unsigned)numConfs, ps);
  }
  if (ids.empty()) throw std::runtime_error("ETKDG could not embed this molecule");

  if (optimize == "mmff") {
    // Python wrapper defaults: nonBondedThresh = 100.0, ignoreInterfragInteractions = true
    if (numConfs <= 1) {
      auto r = MMFF::MMFFOptimizeMolecule(*mol, maxIters, "MMFF94", 100.0, ids[0], true);
      res.push_back(r);
    } else {
      MMFF::MMFFOptimizeMoleculeConfs(*mol, res, 1, maxIters, "MMFF94", 100.0, true);
    }
    mmffOK = !res.empty() && res[0].first != -1;
  } else if (optimize != "none") {
    throw std::runtime_error("optimize must be 'mmff' or 'none'");
  }

  // best conformer: lowest MMFF energy among converged (flag 0), else the first
  size_t best = 0;
  double bestE = 0;
  bool haveBest = false;
  for (size_t k = 0; k < res.size() && k < ids.size(); ++k) {
    if (res[k].first == 0 && (!haveBest || res[k].second < bestE)) {
      best = k; bestE = res[k].second; haveBest = true;
    }
  }

  if (opts.boolean("kekulize", false)) MolOps::Kekulize(*mol, false);
  std::ostringstream o;
  o << "{\"mol\":";
  putRMol(o, *mol, &mol->getConformer(ids[best]));
  o << ",\"mmff\":" << (optimize == "mmff" ? (mmffOK ? "\"ok\"" : "\"untyped\"") : "\"none\"")
    << ",\"best\":" << ids[best] << ",\"confs\":[";
  for (size_t k = 0; k < ids.size(); ++k) {
    if (k) o << ",";
    o << "{\"id\":" << ids[k] << ",\"coords\":";
    putCoords(o, mol->getConformer(ids[k]));
    o << ",\"energy\":";
    if (k < res.size() && res[k].first != -1) putNum(o, res[k].second); else o << "null";
    o << ",\"status\":" << (k < res.size() ? res[k].first : -1) << "}";
  }
  o << "]}";
  return o.str();
}

// ---------------------------------------------------------------------------------------------
// 3. add_hs
// ---------------------------------------------------------------------------------------------

std::string addHsImpl(const std::string &inJSON, const std::string &optsJSON) {
  J in = parseJSON(inJSON);
  J opts = parseJSON(optsJSON);
  auto mol = buildMol(in, opts.boolean("aromaticFlags", false));
  std::string san = opts.str("sanitize", "fallback");
  if (san == "full") sanitizeOrFallback(*mol, false);
  else if (san == "fallback") sanitizeOrFallback(*mol, true);
  else if (san == "none") mol->updatePropertyCache(false);
  else throw std::runtime_error("sanitize must be full|fallback|none");
  MolOps::addHs(*mol, /*explicitOnly=*/false, /*addCoords=*/true);
  std::ostringstream o;
  putRMol(o, *mol, mol->getNumConformers() ? &mol->getConformer() : nullptr);
  return o.str();
}

// ---------------------------------------------------------------------------------------------
// 4. determine_bonds
// ---------------------------------------------------------------------------------------------

std::string determineBondsImpl(const std::string &numJSON, const std::string &coordJSON, int charge) {
  J nums = parseJSON(numJSON), crd = parseJSON(coordJSON);
  if (nums.t != J::ARR || crd.t != J::ARR || nums.a.size() != crd.a.size())
    throw std::runtime_error("numbers and coords must be arrays of equal length");
  RWMol mol;
  const unsigned n = nums.a.size();
  for (auto &z : nums.a) mol.addAtom(new Atom((int)z.n), false, true);
  auto *conf = new Conformer(n);
  for (unsigned k = 0; k < n; ++k) {
    auto &p = crd.a[k].a;
    conf->setAtomPos(k, RDGeom::Point3D(p[0].n, p[1].n, p[2].n));
  }
  mol.addConformer(conf, true);
  // rdDetermineBonds.DetermineBonds(mol, charge=charge): all other arguments at their defaults
  determineBonds(mol, false, charge);
  std::ostringstream o;
  o << "{\"bonds\":[";
  bool first = true;
  for (auto b : mol.bonds()) {
    if (!first) o << ",";
    first = false;
    o << "{\"i\":" << b->getBeginAtomIdx() << ",\"j\":" << b->getEndAtomIdx() << ",\"type\":";
    putNum(o, b->getBondTypeAsDouble());
    o << "}";
  }
  o << "]}";
  return o.str();
}

// ---------------------------------------------------------------------------------------------
// 5. ff (the tsff.minimize core)
// ---------------------------------------------------------------------------------------------

std::string ffImpl(const std::string &inJSON, const std::string &optsJSON) {
  J in = parseJSON(inJSON);
  J opts = parseJSON(optsJSON);
  auto mol = buildMol(in, opts.boolean("aromaticFlags", false));
  if (!mol->getNumConformers()) throw std::runtime_error("ff needs coords");
  std::string san = opts.str("sanitize", "partial");
  if (san == "partial") {
    // embed._rdkit_graph: SanitizeMol(ALL ^ PROPERTIES), fallback UpdatePropertyCache(False)+FastFindRings
    try {
      unsigned failed = 0;
      MolOps::sanitizeMol(*mol, failed, (unsigned)MolOps::SanitizeFlags::SANITIZE_ALL ^ (unsigned)MolOps::SanitizeFlags::SANITIZE_PROPERTIES);
    } catch (...) {
      mol->updatePropertyCache(false);
      MolOps::fastFindRings(*mol);
    }
    // tsff._graph
    mol->updatePropertyCache(false);
  } else if (san == "none") {
    mol->updatePropertyCache(false);
  } else if (san == "full") {
    MolOps::sanitizeMol(*mol);
  } else {
    throw std::runtime_error("sanitize must be partial|none|full");
  }

  std::string want = opts.str("forcefield", "auto");
  bool ignoreInter = opts.boolean("ignoreInterfragInteractions", false);
  int maxIters = opts.integer("maxIters", 2000);

  std::unique_ptr<ForceFields::ForceField> ff;
  std::string kind;
  if (want == "auto" || want == "mmff") {
    try {
      MMFF::MMFFMolProperties props(*mol);
      if (props.isValid()) {
        ff.reset(MMFF::constructForceField(*mol, &props, 100.0, -1, ignoreInter));
        kind = "MMFF94";
      }
    } catch (...) {
      ff.reset();
    }
    if (!ff && want == "mmff") throw std::runtime_error("MMFF94 cannot type this molecule");
  }
  if (!ff) {
    ff.reset(UFF::constructForceField(*mol, 10.0, -1, ignoreInter));
    kind = "UFF";
  }
  const bool mm = kind == "MMFF94";

  int nc = 0;
  if (auto *cs = opts.get("constraints")) {
    for (auto &c : cs->a) {
      std::string k = c.str("kind", "");
      int i = c.integer("i", -1), j = c.integer("j", -1);
      bool rel = c.boolean("relative", false);
      double mn = c.num("min", 0), mx = c.num("max", 0), fk = c.num("k", 0);
      if (k == "distance") {
        ForceFields::ForceFieldContrib *p;
        if (mm) p = new ForceFields::MMFF::DistanceConstraintContrib(ff.get(), i, j, rel, mn, mx, fk);
        else p = new ForceFields::UFF::DistanceConstraintContrib(ff.get(), i, j, rel, mn, mx, fk);
        ff->contribs().push_back(ForceFields::ContribPtr(p));
      } else if (k == "angle") {
        int l = c.integer("k_atom", -1);
        ForceFields::ForceFieldContrib *p;
        if (mm) p = new ForceFields::MMFF::AngleConstraintContrib(ff.get(), i, j, l, rel, mn, mx, fk);
        else p = new ForceFields::UFF::AngleConstraintContrib(ff.get(), i, j, l, rel, mn, mx, fk);
        ff->contribs().push_back(ForceFields::ContribPtr(p));
      } else {
        throw std::runtime_error("constraint kind must be 'distance' or 'angle'");
      }
      ++nc;
    }
  }
  ff->initialize();
  int rc = ff->minimize(maxIters);
  double e = ff->calcEnergy();
  std::ostringstream o;
  o << "{\"coords\":";
  putCoords(o, mol->getConformer());
  o << ",\"ff\":\"" << kind << "\",\"converged\":" << (rc == 0 ? "true" : "false")
    << ",\"energy\":";
  putNum(o, e);
  o << ",\"nConstraints\":" << nc << "}";
  return o.str();
}

// ---------------------------------------------------------------------------------------------
// 6. molblock
// ---------------------------------------------------------------------------------------------

std::string molblockImpl(const std::string &inJSON) {
  J in = parseJSON(inJSON);
  auto mol = buildMol(in, false);
  mol->updatePropertyCache(false);  // molecule.to_rdkit
  return MolToMolBlock(*mol);
}

}  // namespace

// ---------------------------------------------------------------------------------------------
// embind
// ---------------------------------------------------------------------------------------------

std::string labile_parse(const std::string &text, const std::string &fmt, const std::string &opts) {
  return guarded([&] { return parseImpl(text, fmt, opts); });
}
std::string labile_embed(const std::string &rmol, const std::string &opts) {
  return guarded([&] { return embedImpl(rmol, opts); });
}
std::string labile_add_hs(const std::string &rmol, const std::string &opts) {
  return guarded([&] { return addHsImpl(rmol, opts); });
}
std::string labile_determine_bonds(const std::string &numbers, const std::string &coords, int charge) {
  return guarded([&] { return determineBondsImpl(numbers, coords, charge); });
}
std::string labile_ff(const std::string &rmol, const std::string &opts) {
  return guarded([&] { return ffImpl(rmol, opts); });
}
// returns the mol block text, or {"error": ...} (a mol block never starts with '{')
std::string labile_molblock(const std::string &rmol) {
  return guarded([&] { return molblockImpl(rmol); });
}
std::string labile_version() {
  return std::string("RDKit ") + rdkitVersion + "; " + LABILE_EXT_VERSION;
}

EMSCRIPTEN_BINDINGS(labile_ext) {
  emscripten::function("labile_parse", &labile_parse);
  emscripten::function("labile_embed", &labile_embed);
  emscripten::function("labile_add_hs", &labile_add_hs);
  emscripten::function("labile_determine_bonds", &labile_determine_bonds);
  emscripten::function("labile_ff", &labile_ff);
  emscripten::function("labile_molblock", &labile_molblock);
  emscripten::function("labile_version", &labile_version);
}
