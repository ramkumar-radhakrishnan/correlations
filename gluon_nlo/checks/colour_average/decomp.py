from gen import *
A_=[('D',"x'","w'")]
def L1(p): return [('U',p)]
def Dl(p,q): return [('D',p,q)]
dec={}
dec['I2']=[(-1,[(L1('y'),2),(A_,0),(Dl('x','w'),1)]), (+1,[(L1('w'),1),(A_,0),(Dl('y','w'),2)])]
dec['I3z']=[(+1,[(L1('x'),1),(A_,0),(Dl('z','y'),2)])]
dec['I3w']=[(+1,[(L1('x'),1),(A_,0),(Dl('w','y'),2)])]
dec['I5']=[(+1,[(L1("y'"),2),(A_,0),(Dl('y','z'),1)]), (-1,[(L1('z'),1),(A_,0),(Dl("y'",'x'),2)])]
def III3(L): return [(+1,[(L1('w'),1),(L,0),(Dl('z','x'),2)]), (-1,[(L1('x'),2),(L,0),(Dl('w','y'),1)])]
Ly=[('D',"y'","x'")]; Lz=[('D','z',"x'")]
dec['III3y']=III3(Ly); dec['III3z']=III3(Lz)
dec['III5y']=[(-1,[(L1('x'),1),(Ly,0),(Dl('y','w'),2)])]
dec['III5z']=[(-1,[(L1('x'),1),(Lz,0),(Dl('y','w'),2)])]
dec['III6y']=[(+1,[(L1('y'),1),(Ly,0),(Dl('x','z'),2)])]
dec['III6z']=[(+1,[(L1('y'),1),(Lz,0),(Dl('x','z'),2)])]
def M(wa,p): return [('D','z',wa),('Ud',wa),('U',p)]
def II1(wa,wb,sx,sy,sxx):   # wa: Wilson line of the f-bracket, wb: of the other bracket; slots of x', y, x
    return [(+1,[(L1('z'),sy),([('D','z',wa),('Ud',wa),('D',"x'",wb)],sx),(L1('z'),sxx)]),
            (+1,[(L1('z'),sxx),(M(wa,"x'"),sx),(Dl('z','y'),sy)]),
            (+1,[(L1('z'),sy),([('D',"x'",wb)],sx),(Dl('z','x'),sxx)]),
            (+1,[(L1("x'"),sx),(Dl('z','y'),sy),(Dl('z','x'),sxx)])]
dec['II1a']=II1('w',"w'",0,1,2)
dec['II1b']=II1("w'",'w',1,2,0)
dec['III2']=[(+1,[(L1("x'"),1),(Dl('z','y'),0),(Dl('x','z'),2)]),
             (-1,[(L1('z'),2),(M('w',"x'"),1),(Dl('z','y'),0)])]
