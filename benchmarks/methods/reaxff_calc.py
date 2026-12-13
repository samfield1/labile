"""ReaxFF through the LAMMPS python module (REAXFF + QEQ packages), as an ASE calculator.
Non-periodic: a large box with shrink-wrapped boundaries. Charges from QEq each call.

    from reaxff_calc import ReaxFF
    atoms.calc = ReaxFF("reaxff/ffield.reax.lg")
"""
import numpy as np
from ase.calculators.calculator import Calculator, all_changes

KCAL_EV = 0.0433641043


class ReaxFF(Calculator):
    implemented_properties = ("energy", "forces")

    def __init__(self, ffield, **kw):
        super().__init__(**kw)
        self.ffield = ffield
        self.lmp = None

    def _setup(self, atoms):
        import lammps
        syms = sorted(set(atoms.get_chemical_symbols()))
        lmp = lammps.lammps(cmdargs=["-log", "none", "-screen", "none", "-nocite"])
        c = lmp.command
        c("units real"); c("atom_style charge"); c("atom_modify map array"); c("boundary s s s")
        c("region box block -50 50 -50 50 -50 50"); c(f"create_box {len(syms)} box")
        for k, s in enumerate(syms, 1):
            c(f"mass {k} {atoms[[a.symbol for a in atoms].index(s)].mass}")
        self.types = np.array([syms.index(s) + 1 for s in atoms.get_chemical_symbols()])
        for i, (t, p) in enumerate(zip(self.types, atoms.positions - atoms.positions.mean(0))):
            c(f"create_atoms {t} single {p[0]:.8f} {p[1]:.8f} {p[2]:.8f}")
        lg = " lgvdw yes" if self.ffield.endswith(".lg") else ""  # ReaxFF-lg (Liu 2011) low-gradient dispersion
        c(f"pair_style reaxff NULL checkqeq yes{lg}")
        c(f"pair_coeff * * {self.ffield} {' '.join(syms)}")
        c("fix qeq all qeq/reaxff 1 0.0 10.0 1.0e-8 reaxff maxiter 1000")
        c("neighbor 2.0 bin"); c("neigh_modify every 1 delay 0 check yes")
        self.lmp = lmp

    def calculate(self, atoms=None, properties=("energy",), system_changes=all_changes):
        super().calculate(atoms, properties, system_changes)
        if self.lmp is None or "numbers" in system_changes:
            self._setup(self.atoms)
        x = self.atoms.positions - self.atoms.positions.mean(0)
        self.lmp.scatter_atoms("x", 1, 3, np.ctypeslib.as_ctypes(x.ravel().astype(np.float64)))
        self.lmp.command("run 0 post no")
        e = self.lmp.get_thermo("pe") * KCAL_EV
        f = np.ctypeslib.as_array(self.lmp.gather_atoms("f", 1, 3)).reshape(-1, 3) * KCAL_EV
        self.results = {"energy": e, "forces": f.copy()}
