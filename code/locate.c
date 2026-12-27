/* Non-rigorous quad-precision bisection for b=-F'(0). Output is only a guess, proved later.
   usage: locate massive|massless ; prints a with b in [a,a+1]/2^100 */
#include <stdio.h>
#include <string.h>
typedef __float128 T;
#define N 60
#define NO 110
static T m2;
static T cv(const T*a,const T*b,int k){T s=0;for(int i=0;i<=k;i++)s+=a[i]*b[k-i];return s;}
static T cv1(const T*a,const T*b,int k){T s=0;for(int i=1;i<=k;i++)s+=a[i]*b[k-i];return s;}
static int shoot(T b,T Rs){
  static T q[NO],s[NO],c[NO],ss[NO],sc[NO],qq[NO],K[NO],den[NO],nu[NO];
  T r=0.25Q,M=r*r;
  memset(q,0,sizeof q);memset(s,0,sizeof s);memset(c,0,sizeof c);
  q[0]=s[0]=b;c[0]=1;
  for(int k=0;k<NO;k++){
    if(k){ c[k]=-cv(s,q,k-1)/(2*k); }
    ss[k]=cv(s,s,k);qq[k]=cv(q,q,k);sc[k]=cv(s,c,k);K[k]=qq[k]-ss[k]-(k==0);
    T P=cv(sc,K,k); den[k]=2*ss[k]+(k==0);
    T n=-2*q[k]-2*P-(k?m2*s[k-1]:0);
    nu[k]=(n-cv1(den,nu,k))/den[0];
    if(!k)continue;
    T rq=nu[k],rs=cv(c,q,k)-s[k],d=2*k*(2*k+3);
    q[k]=((2*k+1)*rq+2*rs)/d;s[k]=(rq+(2*k+2)*rs)/d;
    ss[k]=cv(s,s,k);qq[k]=cv(q,q,k);sc[k]=cv(s,c,k);K[k]=qq[k]-ss[k];den[k]=2*ss[k];
    nu[k]=(-2*q[k]-2*cv(sc,K,k)-m2*s[k-1]-cv1(den,nu,k))/den[0];
  }
  T a=0,e=0,f=0;for(int k=NO-1;k>=0;k--){a=a*M+q[k];e=e*M+s[k];f=f*M+c[k];}
  T S=r*e,C=-f,G=-a;
  while(r<Rs){
    T h=r/12; if(m2>0&&h>0.25Q)h=0.25Q;
    T x[N+1],y[N+1],z[N+1],s2[N],g2[N],X[N],KK[N],SC[N],n[N],P[N],r2[N],rr;
    memset(r2,0,sizeof r2);r2[0]=r*r;r2[1]=2*r;r2[2]=1;
    x[0]=S;y[0]=C;z[0]=G;
    for(int k=0;k<N;k++){
      s2[k]=cv(x,x,k);g2[k]=cv(z,z,k);SC[k]=cv(x,y,k);
      rr=s2[k];for(int i=1;i<=2&&i<=k;i++)rr-=r2[i]*X[k-i];X[k]=rr/r2[0];
      KK[k]=g2[k]-X[k]-(k==0);P[k]=r2[k]+2*s2[k];
      n[k]=(m2*cv(r2,x,k)-2*(r*z[k]+(k?z[k-1]:0))-2*cv(SC,KK,k)-cv1(P,n,k))/P[0];
      x[k+1]=cv(y,z,k)/(k+1);y[k+1]=-cv(x,z,k)/(k+1);z[k+1]=n[k]/(k+1);
    }
    S=x[N];C=y[N];G=z[N];for(int k=N-1;k>=0;k--){S=S*h+x[k];C=C*h+y[k];G=G*h+z[k];}
    r+=h; if(S<0)return 1; if(G>0)return -1;
  }
  return 0;
}
int main(int n,char**v){
  int ms=!strcmp(v[1],"massive"); m2=ms?(T)(263*263)/250000:0; T Rs=ms?300:1e30Q;
  T d=1;for(int i=0;i<100;i++)d*=2;
  __int128 a=(__int128)((ms?2.2620Q:2.0075Q)*d),z=(__int128)((ms?2.2622Q:2.0076Q)*d);
  int ea=shoot((T)a/d,Rs),ez=shoot((T)z/d,Rs); if(ea*ez!=-1){puts("bad start");return 1;}
  while(z-a>1){__int128 mid=(a+z)/2;int e=shoot((T)mid/d,Rs);if(!e)break;if(e==ea)a=mid;else z=mid;}
  double w=(double)(z-a);char B[60];int i=59;B[i]=0;for(;a;a/=10)B[--i]='0'+(int)(a%10);
  printf("%s width %.0f\n",B+i,w);return 0;
}
