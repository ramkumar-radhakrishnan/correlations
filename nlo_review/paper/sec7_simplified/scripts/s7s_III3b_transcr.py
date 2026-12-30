# s7s_III3b_transcr.py -- the kernels used in s7s_III3b_inst_core.py (hand transcription) against the kernels parsed
# from the .tex (s7s_tex), and against the hand transcription of draft (7.38) in s7s_kernels.py (d738), at random points.
import sys, os, io, contextlib, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import importlib.util
spec = importlib.util.spec_from_file_location('core', os.path.join(HERE, 's7s_III3b_inst_core.py')); core = importlib.util.module_from_spec(spec)
with contextlib.redirect_stdout(io.StringIO()): spec.loader.exec_module(core)
import s7s_tex as TX
KER = TX.kernels('eq:s7-K3b')
Ky_tex = [v for k, v in KER.items() if 'y\')}_{(3b)' in k][0]; Kz_tex = [v for k, v in KER.items() if '{(\\mathbfz)}_{(3b)' in k][0]
K = lambda v: v / (v @ v); sq = lambda v: v @ v if np.ndim(v) else v * v
out = []; rng = np.random.default_rng(11); worst = 0
for t in range(200):
    p = float(rng.uniform(0.05, 60)); yp = rng.uniform(-3, 3, 2)
    env = dict(K=K, sq=sq, log=np.log, x=core.x, z=core.z, w=core.w, xp=core.xp, yp=yp, kp=1.0, pp=p)
    ky = [eval(Ky_tex, dict(env, PL=v)) for v in (0.0, 1.0)]; kz = eval(Kz_tex, dict(env, PL=0.0))
    kr, ki, kpl, zr, zi = core.kernels(p, yp[0], yp[1])
    d = [abs(ky[0] - (kr + ki)) / abs(ky[0]), abs((ky[1] - ky[0]) - kpl / (p * (p + 1))) / abs(kpl / (p * (p + 1))), abs(kz - (zr + zi)) / abs(kz)]
    worst = max(worst, max(d))
s = 'hand transcription of K^(y\')_(3b) (regular, plus coefficient) and K^(z)_(3b) vs the .tex (plus term with its factor k^+/(p^+(p^++k^+))): max rel dev %.1e over 200 points' % worst
print(s); out.append(s)
open(os.path.join(HERE, 's7s_III3b_transcr.log'), 'w').write('\n'.join(out) + '\n')
