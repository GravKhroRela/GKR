/* V 1279 - equilibre spherique de la charge (unites a0=1, r en kpc catalogue) + ajustement LM.
 modele: 0 loi ; 1 kappa constant (p=q) ; 2 GL-B (p=w=q/s) ; 3 n=2 (p=U1'(q))
 E = sum r^2 dr [V(q)-g q] + kappa/2 [ sum_liens r^2 (dp)^2/h + sum 2 T(q)^2 dr ],  T = q | w | q U1'' */
#include <math.h>
#include <string.h>
#define NM 6001
static double law_s(double g){ /* g s = 2(1-s)^2(1+s) , g>=0 */
  if(g<=0) return 1; double lo=0,hi=1,s=g<1?1-0.5*sqrt(g):2/(g+2);
  for(int k=0;k<100;k++){ double f=2*(1-s)*(1-s)*(1+s)-g*s; if(f>0) lo=s; else hi=s;
    double d=-4*(1-s)*(1+s)+2*(1-s)*(1-s)-g; double n=s-f/d; if(!(n>lo&&n<hi)) n=.5*(lo+hi);
    if(fabs(n-s)<1e-15) {s=n;break;} s=n;} return s;}
double law_q(double g){double s=law_s(fabs(g));double q=(1-s)*(1+s);return g<0?-q:q;}
static double p_of_q(int m,double q){double a=fabs(q),s=sqrt(1-a),p=a; if(m==2)p=a/s; if(m==3)p=a*(2/s-1); return q<0?-p:p;}
static double s_of_p(int m,double a){ if(m==1) return sqrt(1-a); if(m==2) return 2/(a+sqrt(a*a+4));
  double lo=0,hi=1,s=1/(1+a*.5); if(a<1) s=1-a/2+a*a*.1; /* (1-s^2)(2-s)=a s */
  for(int k=0;k<100;k++){double f=(1-s*s)*(2-s)-a*s; if(f>0)lo=s;else hi=s; double d=-2*s*(2-s)-(1-s*s)-a; double n=s-f/d;
   if(!(n>lo&&n<hi))n=.5*(lo+hi); if(fabs(n-s)<1e-15){s=n;break;} s=n;} return s;}
/* energie locale, derivees /p ; wv=r^2dr, wt=kappa*dr */
static double loc(int m,double p,double g,double wv,double wt,double*d1,double*d2,double*d2p,double*qo){
  double sg=p<0?-1:1,a=fabs(p); g*=sg; double s=s_of_p(m,a),q; q=(m==1)?a:(1-s)*(1+s);
  double om=(m==1)? q/(1+s) : 1-s;
  double V=om*om*om*(5./3+s),V1=2*q*om/s,V2=1/s+1/(s*s*s)-2,qp,qpp,T,Tp,Tpp;
  if(m==1){qp=1;qpp=0;T=a;Tp=1;Tpp=0;}
  else if(m==2){qp=2*s*s*s/(1+s*s);qpp=-s*(3+s*s)/((1+s*s)*(1+s*s))*qp;T=a;Tp=1;Tpp=0;}
  else {double i=1/s,i3=i*i*i,i5=i3*i*i,D=i+i3-1,Dq=.5*(i3+3*i5),Dqq=.25*(3*i5+15*i5*i*i);
    qp=1/D;qpp=-Dq/(D*D*D);double Tq=D+q*Dq,Tqq=2*Dq+q*Dqq;T=q*D;Tp=Tq*qp;Tpp=Tqq*qp*qp+Tq*qpp;}
  *d1=sg*(wv*(V1-g)*qp+2*wt*T*Tp);
  double c=wv*(V1-g)*qpp, t=2*wt*T*Tpp, b=wv*V2*qp*qp+2*wt*Tp*Tp;
  *d2=b+c+t; *d2p=b+(c>0?c:0)+(t>0?t:0); *qo=sg*q;
  return wv*(V-g*q)+wt*T*T;}
/* resout ; r[0]=0..r[N]; g aux noeuds; init: facteur sur p de depart (1=loi) ; retourne nb iter (<0 echec) */
int solve(int m,int N,const double*r,const double*g,double kap,double init,double*q,double*Eout,double*res){
  static double p[NM],pn[NM],d1[NM],d2[NM],dp2[NM],L[NM],wv[NM],wt[NM],c[NM],x[NM],b[NM];
  if(m==0||kap<=0){for(int j=0;j<=N;j++)q[j]=j?law_q(g[j]):0;return 0;}
  for(int j=1;j<=N;j++)L[j]=kap*pow(.5*(r[j]+r[j-1]),2)/(r[j]-r[j-1]);
  for(int j=1;j<N;j++){double dr=.5*(r[j+1]-r[j-1]);wv[j]=r[j]*r[j]*dr;wt[j]=kap*dr;}
  p[0]=0;q[0]=0;for(int j=1;j<=N;j++){q[j]=law_q(g[j]);p[j]=p_of_q(m,q[j])*(j<N?init:1);}
  double E=0;int it;
  #define EN(P,EE) {EE=0;for(int j=1;j<N;j++)EE+=loc(m,P[j],g[j],wv[j],wt[j],d1+j,d2+j,dp2+j,q+j);for(int j=1;j<=N;j++)EE+=.5*L[j]*(P[j]-P[j-1])*(P[j]-P[j-1]);}
  EN(p,E)
  for(it=1;it<=400;it++){
    for(int j=1;j<N;j++)b[j]=-(d1[j]+L[j]*(p[j]-p[j-1])-L[j+1]*(p[j+1]-p[j]));
    int ok=0;
    for(int tr=0;tr<2&&!ok;tr++){ok=1;double*H=tr?dp2:d2;double prev=0,px=0;
      for(int j=1;j<N;j++){double D=H[j]+L[j]+L[j+1]-(j>1?L[j]*prev:0);if(!(D>0)){ok=0;break;}
        c[j]=L[j+1]/D;x[j]=(b[j]+(j>1?L[j]*px:0))/D;prev=c[j];px=x[j];}}
    if(!ok)return -1;
    for(int j=N-2;j>=1;j--)x[j]+=c[j]*x[j+1];
    double al=1,mx=0,sl=0;
    for(int j=1;j<N;j++){double e=fabs(x[j])/(fabs(p[j])+1e-6);if(e>mx)mx=e;sl-=b[j]*x[j];
      if(m==1){double lim=x[j]>0?(1-p[j]):(1+p[j]);if(fabs(x[j])*al>.95*lim)al=.95*lim/fabs(x[j]);}}
    double En;int k;
    for(k=0;k<50;k++){for(int j=1;j<N;j++)pn[j]=p[j]+al*x[j];pn[0]=0;pn[N]=p[N];EN(pn,En)
      if(En<=E+1e-4*al*sl+1e-12*fabs(E)||mx<1e-7)break;al*=.5;}
    memcpy(p,pn,(N+1)*sizeof(double));E=En;
    if(mx<1e-8&&al>.99)break;}
  double rm=0;for(int j=1;j<N;j++){double R=d1[j]+L[j]*(p[j]-p[j-1])-L[j+1]*(p[j+1]-p[j]);R=fabs(R)/(wv[j]*(fabs(g[j])+1e-9));if(R>rm)rm=R;}
  q[N]=law_q(g[N]);if(Eout)*Eout=E;if(res)*res=rm;return it>400?-2:it;}
/* donnees galaxie */
typedef struct{int m,N,n;const double*r,*Gg,*Gs;const int*j0;const double*wj;const double*rd,*Vo,*eV,*bg,*bs;double sD,i0,si,kap;int fk;long ns;}Gal;
/* th = ln(U/0.5), fD, i(deg), log10 kappa */
static int resid(Gal*G,const double*th,double*R){
  static double g[NM],q[NM];double U=.5*exp(th[0]);
  for(int j=0;j<=G->N;j++)g[j]=G->Gg[j]+U*G->Gs[j];
  double kap=G->fk?pow(10,th[3]):G->kap;
  int rc=solve(G->m,G->N,G->r,g,kap/(th[1]*th[1]),1,q,0,0);G->ns++;if(rc<0)return rc;
  double k=sin(G->i0*M_PI/180)/sin(th[2]*M_PI/180);
  for(int i=0;i<G->n;i++){double gb=G->bg[i]+U*G->bs[i],qq;
    if(G->m==0)qq=law_q(gb);else{int j=G->j0[i];qq=q[j]*(1-G->wj[i])+q[j+1]*G->wj[i];}
    double V2=th[1]*G->rd[i]*(gb+qq)*3493.0*G->bs[-1];
    double V=V2>0?sqrt(V2):0;R[i]=(G->Vo[i]-V/k)/G->eV[i];}
  int n=G->n;R[n]=th[0]/(.1*M_LN10);R[n+1]=(th[1]-1)/G->sD;R[n+2]=(th[2]-G->i0)/G->si;return 0;}
/* bs[-1] = a0/3493 (en (km/s)^2/kpc) */
double fit(int m,int N,int n,const double*r,const double*Gg,const double*Gs,const int*j0,const double*wj,const double*rd,const double*Vo,const double*eV,const double*bg,const double*bs1,
  double sD,double i0,double si,double kap,int fk,double*th,double*chidat,long*ns){
  Gal G={m,N,n,r,Gg,Gs,j0,wj,rd,Vo,eV,bg,bs1+1,sD,i0,si,kap,fk,0};
  static double R[400],Rn[400],J[4][400];int P=fk?4:3,M=n+3;
  double lo[4]={-4.6,.2,5,-3},hi[4]={3,4,90,1.4771212547196624},h[4]={1e-4,1e-4,1e-2,1e-3};
  if(resid(&G,th,R)<0)return -1;double c=0;for(int i=0;i<M;i++)c+=R[i]*R[i];
  double lam=1e-3;int still=0;
  for(int it=0;it<200;it++){
    for(int a=0;a<P;a++){double t=th[a],hh=(t+h[a]>hi[a])?-h[a]:h[a];th[a]=t+hh;if(resid(&G,th,Rn)<0)return -1;th[a]=t;for(int i=0;i<M;i++)J[a][i]=(Rn[i]-R[i])/hh;}
    double A[4][4],b[4];for(int a=0;a<P;a++){b[a]=0;for(int i=0;i<M;i++)b[a]-=J[a][i]*R[i];for(int d=0;d<P;d++){A[a][d]=0;for(int i=0;i<M;i++)A[a][d]+=J[a][i]*J[d][i];}}
    int fr[4];for(int a=0;a<P;a++)fr[a]=!((th[a]<=lo[a]&&b[a]<0)||(th[a]>=hi[a]&&b[a]>0));
    int acc=0;double dc=0;
    for(int tr=0;tr<25;tr++){double B[4][5];
      for(int a=0;a<P;a++){for(int d=0;d<P;d++)B[a][d]=(fr[a]&&fr[d])?A[a][d]:(a==d);B[a][a]*=1+lam;B[a][a]+=1e-12;B[a][P]=fr[a]?b[a]:0;}
      for(int a=0;a<P;a++)for(int e=0;e<P;e++)if(e!=a){double f=B[e][a]/B[a][a];for(int d=a;d<=P;d++)B[e][d]-=f*B[a][d];}
      double tn[4];tn[3]=th[3];for(int a=0;a<P;a++){tn[a]=th[a]+B[a][P]/B[a][a];if(tn[a]<lo[a])tn[a]=lo[a];if(tn[a]>hi[a])tn[a]=hi[a];}
      double cn=0;if(resid(&G,tn,Rn)<0)cn=1e300;else for(int i=0;i<M;i++)cn+=Rn[i]*Rn[i];
      if(cn<c){dc=c-cn;c=cn;memcpy(th,tn,P*sizeof(double));memcpy(R,Rn,M*sizeof(double));lam*=.2;if(lam<1e-9)lam=1e-9;acc=1;break;}
      lam*=6;if(lam>1e12)break;}
    if(!acc)break; if(dc<1e-5){if(++still>=2)break;}else still=0;}
  double cd=0;for(int i=0;i<n;i++)cd+=R[i]*R[i];*chidat=cd;*ns=G.ns;return c;}
