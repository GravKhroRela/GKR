# relance les controles et ecrit les sorties .txt
import subprocess,sys
V='/home/claude/dossiers/1279_cohesion_gap/V/'
for s,o,pre in (('test','test',''),('bvp','bvp',''),('B23','B23',''),('B23b','B23b',''),('B1','B1',''),('B1b','B1b',''),('analyse','analyse_N400','NG=400;'),('analyse','analyse_N800','NG=800;')):
    c=pre+f"exec(compile(open('{V}v1279_{s}.py').read(),'{s}','exec'))"
    r=subprocess.run([sys.executable,'-c',c],capture_output=True,text=True); open(V+f'v1279_{o}.txt','w').write(r.stdout+r.stderr[-1500:]); print(o,r.returncode,r.stderr[-300:])
print(open(V+'v1279_analyse_N800.txt').read())
