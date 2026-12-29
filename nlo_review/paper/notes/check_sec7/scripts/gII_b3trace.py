#!/usr/bin/env python3
# gII_b3trace.py -- trace form, with two differences, of the delta(x'-y) contact term of (7.46)
import sys
sys.argv = ['x']
src = open(__file__.replace('gII_b3trace.py', 'gII_colour.py')).read().replace("if __name__ == '__main__':\n    main()", '')
exec(src)
for N in (2, 3, 4):
    c = Ctx(N); worst = [0, 0, 0]
    for _ in range(50):
        U = {k: adj(randSU(N), c.t) for k in ('x', 'xp', 'y', 'z', 'w', 'wp')}
        Ud = {k: v.T for k, v in U.items()}
        b3_draft = (TT(c, Ud['w'] @ U['xp'], (Ud['xp'] - Ud['z']) @ U['w'])
                    - TT(c, U['xp'] @ Ud['x'], U['z'] @ (Ud['xp'] - Ud['z'])))
        b3_beta = b3_simpl(c, U)
        b3_tr = (-TT(c, U['xp'] @ Ud['x'], (U['z'] - U['w']) @ (Ud['xp'] - Ud['z']))
                 - TT(c, U['xp'] @ (Ud['x'] - Ud['w']), U['w'] @ (Ud['xp'] - Ud['z'])))
        # first trace of the draft written in the same pattern
        t1 = TT(c, U['xp'] @ Ud['w'], U['w'] @ (Ud['xp'] - Ud['z']))
        t1d = TT(c, Ud['w'] @ U['xp'], (Ud['xp'] - Ud['z']) @ U['w'])
        sc = abs(b3_draft)
        worst = [max(worst[0], abs(b3_draft - b3_beta) / sc), max(worst[1], abs(b3_draft - b3_tr) / sc), max(worst[2], abs(t1 - t1d) / abs(t1d))]
    print('SU(%d): contact b3: draft vs beta-form %.1e ; draft vs two-difference trace form %.1e ; pattern identity %.1e' % (N, *worst))
