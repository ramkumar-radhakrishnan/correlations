import sys; import os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from dil import *
B={}
# Born: Tr{(U^dag(x')-U^dag(w'))(U(w)-U(x))}
B['LO']=(lambda u: tr((Ud(u['xp'])-Ud(u['wp']))@(u['w']-u['x'])), ['xp','wp','w','x'])
# I.II(2b) delta(x'-x) bracket  (x'=x)
B['2b_xpx']=(lambda u: -N*tr(Ud(u['x'])@u['y'])+N*tr(Ud(u['x'])@u['w'])-N*tr(Ud(u['w'])@u['wp'])+TT(Ud(u['x'])@u['y'],Ud(u['y'])@u['wp']),['x','y','w','wp'])
# I.II(2b) delta(x'-y) bracket (x'=y), enters with overall minus
B['2b_xpy']=(lambda u: -N*tr(Ud(u['x'])@u['y'])+N*tr(Ud(u['y'])@u['w'])-N*tr(Ud(u['w'])@u['wp'])+TT(Ud(u['x'])@u['y'],Ud(u['y'])@u['wp']),['x','y','w','wp'])
# I.III first part, three brackets
B['3_xpx']=(lambda u: N*tr(Ud(u['x'])@u['y'])-N*tr(Ud(u['x'])@u['z'])-TT(Ud(u['x'])@u['y'],Ud(u['y'])@u['wp'])+TT(Ud(u['x'])@u['z'],Ud(u['z'])@u['wp']),['x','y','z','wp'])
B['3_yx']=(lambda u: N*tr(Ud(u['x'])@u['xp'])-N*tr(Ud(u['x'])@u['wp'])-TT(Ud(u['x'])@u['xp'],Ud(u['xp'])@u['z'])+TT(Ud(u['x'])@u['z'],Ud(u['z'])@u['wp']),['x','xp','z','wp'])
B['3_xpy']=(lambda u: N*tr(Ud(u['x'])@u['y'])-TT(Ud(u['x'])@u['y'],Ud(u['y'])@u['z'])-TT(Ud(u['x'])@u['y'],Ud(u['y'])@u['wp'])+TT(Ud(u['x'])@u['z'],Ud(u['z'])@u['wp']),['x','y','z','wp'])
# I.V(5a) brackets
B['5a_xpy']=(lambda u: N*tr(Ud(u['y'])@u['yp'])-TT(Ud(u['x'])@u['y'],Ud(u['y'])@u['z'])+TT(Ud(u['x'])@u['z'],Ud(u['z'])@u['wp'])-TT(Ud(u['y'])@u['yp'],Ud(u['yp'])@u['wp']),['x','y','yp','z','wp'])
B['5a_xpyp']=(lambda u: N*tr(Ud(u['y'])@u['yp'])-TT(Ud(u['x'])@u['yp'],Ud(u['yp'])@u['z'])+TT(Ud(u['x'])@u['z'],Ud(u['z'])@u['wp'])-TT(Ud(u['y'])@u['yp'],Ud(u['yp'])@u['wp']),['x','y','yp','z','wp'])
# I.V(5b) brackets
B['5b_1']=(lambda u: N*tr((Ud(u['xp'])-Ud(u['wp']))@u['y'])-TT(Ud(u['x'])@u['xp'],Ud(u['xp'])@u['z'])+TT(Ud(u['x'])@u['z'],Ud(u['z'])@u['wp']),['xp','wp','y','x','z'])
B['5b_2']=(lambda u: tr((Ud(u['xp'])-Ud(u['wp']))@(u['y']-u['x'])),['xp','wp','y','x'])
for k,(F,p) in B.items():
    F0,c=quad(F,p); print(f"{k:9s} F0={F0:8.3f}  ", c)
