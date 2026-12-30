# s7s_III3b_inst_hi.py -- continuation of s7s_III3b_inst.py to larger p^+ (finer grids), same configuration and kernels.
import numpy as np, os, sys, importlib.util
HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location('base', os.path.join(HERE, 's7s_III3b_inst_core.py')); base = importlib.util.module_from_spec(spec); spec.loader.exec_module(base)
out = []
def pr(*a): s = ' '.join(str(x) for x in a); print(s, flush=True); out.append(s)
pr('   p+   grid(Rcut,dr,nth)        |q|*|inst_y\'|  |q|*|inst_z|  q^2*|inst_y\'+inst_z|  p+^2*|reg|   p+^2*|F|      F')
for p, Rc, dr, nth in ((15, 3.0, 0.003, 3072), (31, 3.0, 0.003, 4096), (63, 3.0, 0.002, 8192), (127, 2.5, 0.0015, 12288)):
    o = base.Fp(p, Rc, dr, nth); qq = 1 + p
    pr('%5d   (%.1f,%.4f,%5d)   %10.4f   %10.4f   %12.4f   %10.4f   %10.4f   %.5e %+.5ei' % (p, Rc, dr, nth, qq * abs(o[1]), qq * abs(o[4]),
        qq**2 * abs(o[1] + o[4]), p**2 * abs(o[0] + o[2] + o[3]), p**2 * abs(o[5]), o[5].real, o[5].imag))
open(os.path.join(HERE, 's7s_III3b_inst_hi.log'), 'w').write('\n'.join(out) + '\n')
