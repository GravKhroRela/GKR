
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
/* unités : kpc, Myr, Msun */
const double G=4.498e-12, A0=3.653e-3;
double MB, LNL, VF;
void mw(double*x,double*a){ double r=sqrt(x[0]*x[0]+x[1]*x[1]+x[2]*x[2]+0.01);
  double gN=G*MB/(r*r); double g=0.5*gN+sqrt(0.25*gN*gN+gN*A0); for(int k=0;k<3;k++) a[k]=-g*x[k]/r; }
void fric(double*x,double*v,double M,double*a){ double r=sqrt(x[0]*x[0]+x[1]*x[1]+x[2]*x[2]); double s=sqrt(v[0]*v[0]+v[1]*v[1]+v[2]*v[2])+1e-9;
  double rho=VF*VF/(4*M_PI*G*r*r); double sig=VF/sqrt(2.0); double X=s/(sqrt(2.0)*sig);
  double F=erf(X)-2*X/sqrt(M_PI)*exp(-X*X); double df=4*M_PI*G*G*M*rho*LNL*F/(s*s);
  for(int k=0;k<3;k++) a[k]=-df*v[k]/s; }
int main(int argc,char**argv){
  MB=atof(argv[1]); LNL=atof(argv[2]); double M0=atof(argv[3]), ah=atof(argv[4]); int N=atoi(argv[5]); double Tback=atof(argv[6]); double Mbar=atof(argv[7]);
  VF=pow(G*MB*A0,0.25);
  /* 1) orbite rétrograde du centre (masse M0+Mbar), frottement inversé */
  double x[3]={-1.0,-41.0,-28.0}, v[3]={-57*1.0227e-3,-226*1.0227e-3,221*1.0227e-3}; double dt=0.5,a[3],b[3];
  double rmax=0,tap=0; for(double t=0;t<Tback;t+=dt){ mw(x,a); fric(x,v,M0+Mbar,b); for(int k=0;k<3;k++) v[k]-=dt*(a[k]+b[k])*0.5; for(int k=0;k<3;k++) x[k]-=dt*v[k];
     mw(x,a); fric(x,v,M0+Mbar,b); for(int k=0;k<3;k++) v[k]-=dt*(a[k]+b[k])*0.5; double r=sqrt(x[0]*x[0]+x[1]*x[1]+x[2]*x[2]); if(r>rmax){ rmax=r; tap=t+dt;} }
  double r0=sqrt(x[0]*x[0]+x[1]*x[1]+x[2]*x[2]);
  printf("RETRO r_depart=%.1f rmax=%.1f t_apo=%.0f\n",r0,rmax,tap);
  /* 2) halo de Hernquist vivant */
  srand(12345); int Nt=N+1; double *P=malloc(sizeof(double)*Nt*3),*V=malloc(sizeof(double)*Nt*3),*Acc=malloc(sizeof(double)*Nt*3),*m=malloc(sizeof(double)*Nt);
  double rt=10*ah;
  for(int i=0;i<N;i++){ double r; do{ double u=(double)rand()/RAND_MAX*0.99; r=ah*sqrt(u)/(1-sqrt(u)); }while(r>rt);
    double ct=2.0*rand()/RAND_MAX-1, ph=2*M_PI*rand()/RAND_MAX, st=sqrt(1-ct*ct);
    P[3*i]=r*st*cos(ph);P[3*i+1]=r*st*sin(ph);P[3*i+2]=r*ct;
    double y=r/ah; double s2=G*M0/(12*ah)*(12*y*pow(1+y,3)*log((1+y)/y)-y/(1+y)*(25+52*y+42*y*y+12*y*y*y)); if(s2<0)s2=0; double s=sqrt(s2);
    for(int k=0;k<3;k++){ double u1=(rand()+1.0)/(RAND_MAX+2.0),u2=(rand()+1.0)/(RAND_MAX+2.0); V[3*i+k]=s*sqrt(-2*log(u1))*cos(2*M_PI*u2);} m[i]=M0/N; }
  P[3*N]=P[3*N+1]=P[3*N+2]=0; V[3*N]=V[3*N+1]=V[3*N+2]=0; m[N]=Mbar;
  for(int i=0;i<Nt;i++) for(int k=0;k<3;k++){P[3*i+k]+=x[k]; V[3*i+k]+=v[k];}
  double eps2=1.0, dts=1.0; int nst=(int)(Tback/dts); double cen[3]={x[0],x[1],x[2]}, cv[3]={v[0],v[1],v[2]}; double Mb_now=M0+Mbar;
  /* accélérations */
  #define ACC() { for(int i=0;i<Nt;i++){ double ai[3]; mw(&P[3*i],ai); Acc[3*i]=ai[0];Acc[3*i+1]=ai[1];Acc[3*i+2]=ai[2]; } \
    for(int i=0;i<Nt;i++) for(int j=i+1;j<Nt;j++){ double d0=P[3*j]-P[3*i],d1=P[3*j+1]-P[3*i+1],d2=P[3*j+2]-P[3*i+2]; double e=(i==N||j==N)?4.0:eps2; double r2=d0*d0+d1*d1+d2*d2+e; double ir3=G/(r2*sqrt(r2));\
      Acc[3*i]+=m[j]*ir3*d0;Acc[3*i+1]+=m[j]*ir3*d1;Acc[3*i+2]+=m[j]*ir3*d2; Acc[3*j]-=m[i]*ir3*d0;Acc[3*j+1]-=m[i]*ir3*d1;Acc[3*j+2]-=m[i]*ir3*d2;} \
    double fa[3]; fric(cen,cv,Mb_now,fa); for(int i=0;i<Nt;i++){ double dx=P[3*i]-cen[0],dy=P[3*i+1]-cen[1],dz=P[3*i+2]-cen[2]; if(dx*dx+dy*dy+dz*dz<900){ for(int k=0;k<3;k++) Acc[3*i+k]+=fa[k]; } } }
  ACC();
  int *bnd=malloc(sizeof(int)*Nt);
  for(int s=0;s<nst;s++){
    for(int i=0;i<3*Nt;i++) V[i]+=0.5*dts*Acc[i];
    for(int i=0;i<3*Nt;i++) P[i]+=dts*V[i];
    ACC();
    for(int i=0;i<3*Nt;i++) V[i]+=0.5*dts*Acc[i];
    if(s%20==0||s==nst-1){ /* centre : particule baryonique ; masse liée par itération d'énergie */
      for(int k=0;k<3;k++){cen[k]=P[3*N+k]; cv[k]=V[3*N+k];}
      for(int i=0;i<Nt;i++) bnd[i]=1;
      for(int it=0;it<5;it++){ double Mb=0; double cm[3]={0,0,0},cvv[3]={0,0,0}; for(int i=0;i<Nt;i++) if(bnd[i]){Mb+=m[i]; for(int k=0;k<3;k++){cm[k]+=m[i]*P[3*i+k]; cvv[k]+=m[i]*V[3*i+k];}}
        for(int k=0;k<3;k++){cm[k]/=Mb; cvv[k]/=Mb;}
        int nb=0; for(int i=0;i<Nt;i++){ double pot=0; for(int j=0;j<Nt;j++) if(bnd[j]&&j!=i){ double d0=P[3*j]-P[3*i],d1=P[3*j+1]-P[3*i+1],d2=P[3*j+2]-P[3*i+2]; pot-=G*m[j]/sqrt(d0*d0+d1*d1+d2*d2+eps2);} 
          double ke=0.5*(pow(V[3*i]-cvv[0],2)+pow(V[3*i+1]-cvv[1],2)+pow(V[3*i+2]-cvv[2],2)); bnd[i]=(ke+pot<0)||i==N; }
        for(int k=0;k<3;k++){cen[k]=cm[k];cv[k]=cvv[k];} Mb_now=Mb; }
      double r=sqrt(cen[0]*cen[0]+cen[1]*cen[1]+cen[2]*cen[2]);
      if(s%500==0||s==nst-1) printf("t=%6.0f r=%6.1f M_lie=%.3e\n",s*dts-Tback,r,Mb_now);
    } }
  printf("FINAL M_lie=%.3e r=%.1f\n",Mb_now,sqrt(cen[0]*cen[0]+cen[1]*cen[1]+cen[2]*cen[2]));
  return 0; }
