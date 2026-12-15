// Node smoke test of the browser module: GFN2 energy of water through the exported C API.
import createTblite from "/home/ec2-user/web/tblite.mjs";
const M = await createTblite();
const B = 1 / 0.52917721067;
const num = [8, 1, 1], xyz = [0, 0, 0.11779, 0, 0.755453, -0.471161, 0, -0.755453, -0.471161].map(v => v * B);
const pNum = M._malloc(12), pXyz = M._malloc(72), pQ = M._malloc(8), pU = M._malloc(4), pE = M._malloc(8);
M.HEAP32.set(num, pNum >> 2); M.HEAPF64.set(xyz, pXyz >> 3); M.HEAPF64[pQ >> 3] = 0; M.HEAP32[pU >> 2] = 0;
const err = M._tblite_new_error(), ctx = M._tblite_new_context();
M._tblite_set_context_verbosity(ctx, 0);
const mol = M._tblite_new_structure(err, 3, pNum, pXyz, pQ, pU, 0, 0);
const calc = M._tblite_new_gfn2_calculator(ctx, mol, 0);
const res = M._tblite_new_result();
const t = performance.now();
M._tblite_get_singlepoint(ctx, mol, calc, res);
M._tblite_get_result_energy(err, res, pE);
console.log("GFN2-xTB water energy", M.HEAPF64[pE >> 3].toFixed(12), "Eh;", (performance.now() - t).toFixed(1), "ms");
