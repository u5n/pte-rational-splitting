\\ Independent fixed-degree PTE audit. PARI directly computes each generic quotient from its actual generator/kernel polynomial, rather than using Python Velu sums.
default(parisizemax,400000000);
odd(M)={my(A,B,C,T,U,E,G,ord,im);if(M==1,A=1;C=t;B=2*t;ord=3);if(M==2,A=1+t;C=t;B=2*t;ord=4);if(M==3,A=t^2+2*t-1;C=(2*t-1)/2;B=t*(2*t-1);ord=5);if(M==4,A=t^2;C=t-1;B=2*t*C;ord=6);if(M==5,A=t^2+2*t-2;C=t^2-1;B=2*t*C;ord=6);E=ellinit([0,A,0,B,C^2]);T=[0,C];G=if(M==4,elladd(E,T,[-1,0]),T);if(ellmul(E,G,ord)!=[0],error("order"));forprime(p=2,ord,if(ord%p==0&&ellmul(E,G,ord/p)==[0],error("nonexact order")));im=ellisogeny(E,G,1);return([B/A^2,im[4]/A^2,im[5]/A^3,C^2/A^3,A*C*E.disc]);}
even(M)={my(B=t,S,K,E,im,A=1);if(M==1,K=x);if(M==2,K=x*(x^2+x+t));if(M==3,B=t^2;K=x*(x-t));if(M==4,S=4/(t^2-6*t-3);B=t*S^2;K=x*(x-S)*(x-B/S));E=ellinit([0,A,0,B,0]);im=ellisogeny(E,K,1);return([B,im[4],im[5],E.disc]);}
rats(F)={my(z=List(),fa=factor(F));for(i=1,matsize(fa)[1],if(poldegree(fa[i,1])==1,listput(z,-polcoef(fa[i,1],0)/polcoef(fa[i,1],1))));Vec(z);}
good(f,U)={my(a=numerator(f),b=denominator(f));subst(a,t,U)!=0&&subst(b,t,U)!=0;}
audit(f,g,nu)={my(k=#f,eq=vector(k-2,j,numerator(f[j+1]-subst(g[j+1],t,y))),db=numerator(f[1]-subst(g[1],t,y)),c=fold((a,b)->gcd(a,b),eq),d,nums=List(),rr,roots,h,hit=List());if(db==0,return([]));while(1,d=gcd(c,db);if(poldegree(d,y)<=0&&poldegree(d,t)<=0,break);eq=vector(#eq,i,eq[i]/d);c=fold((a,b)->gcd(a,b),eq));if(poldegree(c,y)>0||poldegree(c,t)>0,error("remaining common component"));for(i=1,#eq,for(j=i+1,#eq,rr=polresultant(eq[i],eq[j],y);if(rr,listput(nums,rr))));rr=fold((a,b)->gcd(a,b),Vec(nums));roots=rats(rr);for(j=1,#roots,my(U=roots[j]);if(!good(f[k],U),next);h=fold((a,b)->gcd(a,b),vector(#eq,i,subst(eq[i],t,U)));if(h==0,error("vertical"));my(vs=rats(h));for(vv=1,#vs,my(V=vs[vv]);if(!good(g[k],V),next);if(subst(f[1],t,U)==subst(g[1],t,V),next);if(vector(k-2,i,subst(f[i+1],t,U))==vector(k-2,i,subst(g[i+1],t,V)),listput(hit,[U,V]))));return(Vec(hit));}
ov=vector(5,i,odd(i));ev=vector(4,i,even(i));
for(i=1,5,print("GENERIC ODD ",i," ",ov[i]));
for(i=1,4,print("GENERIC EVEN ",i," ",ev[i]));
for(i=1,5,for(j=i,5,h=audit(ov[i],ov[j],0);print("ODD PAIR ",[i,j]," ",h);if(#h,error("unexpected odd hit"))));
for(i=1,4,for(j=i,4,h=audit(ev[i],ev[j],0);print("EVEN PAIR ",[i,j]," ",h);if(h!=if(i==1&&j==3,[[81/196,1/14]],[]),error("unexpected even hits"))));
for(i=1,3,F=if(i==1,ellinit([0,0,0,0,1]),if(i==2,ellinit([0,0,0,0,1]),ellinit([0,0,0,-2,1])));G=if(i==1,[0,1],if(i==2,elladd(F,[0,-1],[-1,0]),[0,1]));dst=ellisogeny(F,G,1);print("A=0 ",i," ",dst));
E=ellinit([0,2,0,-3,0]);print("EXCEPTIONAL CURVE ",ellrank(E)," TORSION ",elltors(E));print("NORMAL FINISH");
