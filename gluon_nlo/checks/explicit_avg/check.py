import ev, direct, numpy as np
def check(key,tex,seeds=(0,1)):
    pts,tg=direct.target(key); fn=ev.compile_expr(tex); worst=0; scale=0
    for sd in seeds:
        for smap,Ud,env in ev.placements(pts,sd):
            a=tg(Ud,env['site']); b=fn(env); scale=max(scale,abs(a))
            worst=max(worst,abs(a-b))
    return worst,scale
