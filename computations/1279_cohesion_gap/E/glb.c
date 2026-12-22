// GL-B : J = int r^2 { V(q) - gb q + kap/2 (w'^2 + 2 w^2/r^2) } dr, w = q/s, s = sqrt(1-q/a0)
#include <math.h>
#include <string.h>
#define NM 1300
static double A0;
static double sw(double w){double h=w/A0;return h>0?2/(h+sqrt(h*h+4)):(-h+sqrt(h*h+4))/2;}
static double lawq(double gb){double lo=0,hi=1;for(int i=0;i<70;i++){double p=.5*(lo+hi),s=sqrt(1-p);if(2*p*(1/s-1)*A0>gb)hi=p;else lo=p;}return .5*(lo+hi)*A0;}
static double gbf(double x,const double*r,const double*g,int n){
  if(x<r[0])return fmax(g[0]*x/r[0],1e-8); if(x>r[n-1])return fmax(g[n-1]*r[n-1]*r[n-1]/x/x,1e-8);
  int i=0;while(i<n-2&&x>r[i+1])i++; return fmax(g[i]+(g[i+1]-g[i])*(x-r[i])/(r[i+1]-r[i]),1e-8);}
static double en(int n,const double*w,const double*gb,const double*x,const double*vol,const double*c,double k,double*g,double*hd,double*ho){
  double E=0;for(int i=0;i<n;i++){double s=sw(w[i]),q=A0*(1-s*s),F=2*q*(1/s-1),i2=i?1/(x[i]*x[i]):0;
    double q1=2*s*s*s/(1+s*s),q2=-(6*s*s+2*s*s*s*s)/pow(1+s*s,3)*s*s/A0;
    E+=vol[i]*(A0*A0*pow(1-s,3)*(5./3+s)-gb[i]*q+k*w[i]*w[i]*i2);
    g[i]=vol[i]*((F-gb[i])*q1+2*k*w[i]*i2); hd[i]=vol[i]*((1/s+1/(s*s*s)-2)*q1*q1+(F-gb[i])*q2+2*k*i2);}
  for(int i=0;i<n-1;i++){double D=w[i+1]-w[i],K=c[i]*k;E+=K*D*D/2;g[i]-=K*D;g[i+1]+=K*D;hd[i]+=K;hd[i+1]+=K;ho[i]=-K;}
  return E;}
// resout ; renvoie q aux rayons r ; start multiplie le depart (loi) ; retour = iterations (<0 : echec)
int solve_glb(double a0,int nd,const double*r,const double*g,double k,int N,double fac,double start,double*qd,double*Eout){
  A0=a0;int n=N+1;static _Thread_local double x[NM],vol[NM],c[NM],gb[NM],w[NM],wn[NM],G[NM],H[NM],O[NM],Gn[NM],Hn[NM],On[NM],d[NM],y[NM];
  double R=fac*r[nd-1];x[0]=0;for(int i=0;i<N;i++)x[i+1]=R*pow(1e-3,1-(double)i/(N-1));
  for(int i=0;i<n;i++){double a=i?.5*(x[i]+x[i-1]):0,b=i<n-1?.5*(x[i]+x[i+1]):x[n-1];vol[i]=(b*b*b-a*a*a)/3;gb[i]=i?gbf(x[i],r,g,nd):0;}
  for(int i=0;i<n-1;i++){double dx=x[i+1]-x[i];c[i]=(pow(x[i+1],3)-pow(x[i],3))/3/(dx*dx);}
  for(int i=0;i<n;i++){double q=i?lawq(gb[i]):0,s=sqrt(1-q/a0);w[i]=q/s*((i==n-1)?1:start);}
  int it,ok=0;double mu=0,E=en(n,w,gb,x,vol,c,k,G,H,O);
  for(it=0;it<400;it++){int bad;
    do{bad=0;for(int i=1;i<n-1;i++){d[i]=H[i]+mu*fabs(H[i])+(i>1?-O[i-1]*O[i-1]/d[i-1]:0);if(!(d[i]>0)){bad=1;break;}y[i]=-G[i]-(i>1?O[i-1]/d[i-1]*y[i-1]:0);}
      if(bad)mu=fmax(1e-6,10*mu);}while(bad&&mu<1e12);
    if(bad)return -1;
    double sl=0;for(int i=n-2;i>=1;i--){y[i]=(y[i]-(i<n-2?O[i]*y[i+1]:0))/d[i];sl+=y[i]*G[i];}
    double t=1,En,dq;for(;;){dq=0;memcpy(wn,w,sizeof(double)*n);for(int i=1;i<n-1;i++){wn[i]=fmax(w[i]+t*y[i],0);dq=fmax(dq,fabs(wn[i]-w[i])/(a0+w[i]));}
      En=en(n,wn,gb,x,vol,c,k,Gn,Hn,On);if(En<=E+1e-4*t*sl||t<1e-6)break;t*=.5;}
    memcpy(w,wn,sizeof(double)*n);memcpy(G,Gn,sizeof(double)*n);memcpy(H,Hn,sizeof(double)*n);memcpy(O,On,sizeof(double)*n);E=En;
    mu=t==1?mu*.1:fmax(mu,1e-8);if(dq<1e-9||(t<1e-6&&dq<1e-7)){ok=1;break;}}
  *Eout=E;for(int j=0;j<nd;j++){int i=0;while(i<n-2&&r[j]>x[i+1])i++;double f=(r[j]-x[i])/(x[i+1]-x[i]);double s0=sw(w[i]),s1=sw(w[i+1]);
    qd[j]=a0*((1-s0*s0)*(1-f)+(1-s1*s1)*f);}
  return ok?it:-2;}
