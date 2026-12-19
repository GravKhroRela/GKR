import sys
t=open('/home/claude/gkr/dossier_1229/V/gkr_v27_ref.tex').read().split('\n')
for w in sys.argv[1:]:
    for i,l in enumerate(t):
        s=0
        while True:
            j=l.find(w,s)
            if j<0: break
            print(i+1,repr(w),'|',l[max(0,j-160):j+110].replace('\n',' '))
            s=j+1
