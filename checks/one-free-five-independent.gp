\\ Independent reconstruction using GP's actual elliptic quotient over two generic fields.
default(parisizemax,400000000);
AA=(t^2-6*t+1)/4;BB=t*(t-1)/2;CC=t^2/4;F=x^3+AA*x^2+BB*x+CC;E=ellinit([0,AA,0,BB,CC]);P=[0,-t/2];if(ellmul(E,P,5)!=[0],error("not order 5"));
imageX(iso)=iso[2][1]/iso[2][3]^2;
V=imageX(ellisogeny(E,P));Gall=subst(F,x,z);
S=ellinit([0,AA,0,BB,-z^3-AA*z^2-BB*z]);K=[z,0];if(ellmul(S,K,2)!=[0],error("not order 2"));
W=imageX(ellisogeny(S,K));
audit(h,d)={my(n=numerator(h),eq=[poldisc(n,x),polresultant(n,F,x)]);for(j=1,2,my(p=if(d==2,polresultant(eq[j],Gall,z),eq[j]),fs=factor(p));print("d=",d," mode=",j," factors=",fs);for(i=1,matsize(fs)[1],my(f=fs[i,1]);if(f==t,next);if(poldegree(f,t)<1||abs(pollead(f))!=1||abs(subst(f,t,0))!=1||subst(f,t,1)==0||subst(f,t,-1)==0,error("root test"))););};
audit(V-x,1);audit(V-W,2);
R=subst(V,x,1/x);DD=x*(x-1/t)^2;qr=divrem(R*DD,DD,x);if(qr[1]!=t^2*x^2+(t^2-t)*x-t,error("quadratic polynomial"));hh=qr[2];cmpdet=polcoef(hh,1)*t^2-polcoef(hh,2)*(t^2-t);if(cmpdet!=-t*(t^2-t+1),error("det"));print("double-pole determinant ",cmpdet);print("NORMAL FINISH");
