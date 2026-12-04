import numpy as np, io, contextlib
base=open('e_879b_base.py').read()
targets=['UGC00128','UGC05750','UGC05005','UGC01230','UGC05999','UGC00731','F583-1','UGC12732']
for tg in targets:
    for dl in np.arange(0.0,0.61,0.05):
        ns={}
        code=base.replace("DLG={}",f"DLG={{'{tg}':{dl}}}").replace("defs.append(dv); worst.append((round(dv,3),t[0]))","defs.append(dv); worst.append((round(dv,3),t[0]))\n        if t[0]=='"+tg+"': RES=dv")
        buf=io.StringIO()
        with contextlib.redirect_stdout(buf), contextlib.redirect_stderr(io.StringIO()): exec(code,ns)
        if ns.get('RES',1)<=0.05: print(f"{tg}: required delta log M200 = {dl:.2f} dex"); break
    else: print(f"{tg}: > 0,6 dex")
