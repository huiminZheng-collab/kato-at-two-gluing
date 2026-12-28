\\ PARI/GP 2.15.5.  gp -q -f -s 256M order288.gp
verify(t)=if(!t,error("certificate failed"));
{pre(N,M,W)=
 my(units=select(u->gcd(u,N)==1,[1..N]), key=H->vecmin(apply(u->(u*H[2,1]%N)*N+(u*H[2,2]%N),units)), reps=List([matid(2)]),pos=vector(N*N),mv=[[0,-1;1,0],[1,1;0,1]], idx=1,h,g,l,G,cs=List(),z,j);
 pos[2]=1;
 while(idx<=#reps,h=reps[idx]; idx++;
  for(i=1,2,g=h*mv[i];l=1+key(g);
   if(!pos[l],listput(reps,g);pos[l]=#reps;next);
   G=g*reps[pos[l]]^(-1);
   if(G[2,1]%N!=0,error("bad coset"));
   if(G[2,1],z=Vec(mseval(M,W,[oo,G[1,1]/G[2,1]]))~; if(z!=vector(#z)~,listput(cs,z)))
  )
 );
 verify(#reps==576 && #cs==219); print("cosets=",#reps,", nonzero closed paths=",#cs); z=Mat(Vec(cs));j=denominator(z);return(mathnf(j*z)/j)
}
{
  N=288; M=msinit(N,2); S=mscuspidal(M); L=mslattice(M,S);
  r=matsize(L)[2];g=r/2;mx=mfsturm([N,2]);
  verify([r,g,mx]==[66,33,96]);
  verify(pre(N,M,L)==matid(r));
  print("HNF of closed periods is I_",r);
  H=vector(mx); H[1]=matid(r);
  for(k=2,mx,
    p=factor(k)[1,1];
    if(p==k,
       H[k]=mshecke(M,k,L);verify(mshecke(M,k)*L==L*H[k]),
       H[k]=H[p]*H[k/p]-if(k%(p*p)==0 && N%p!=0,p*H[k/(p*p)],0)));
  V=matrix(r*r,mx,i,j,H[j][1+(i-1)%r,1+(i-1)\r]);
  verify(denominator(V)==1);
  K=matindexrank(Mod(V,10007))[2];
  verify(#K==g);print("independent Hecke indices ",Vec(K));
  E=ellinit([0,0,0,-1,0]);F=ellinit([0,1,0,-2,0]);
  A=ellan(E,mx);B=ellan(F,mx);for(k=3,mx,if(k%3==0,A[k]=0;B[k]=0));
  verify(valuation(A-B,2)==2);
  \\ Verify actual eigenspaces by intersecting kernels on the integral basis.
  for(j=1,2,
    a=if(j==1,A,B);
    Z=matid(r);
    forprime(p=2,mx,if(matsize(Z)[2]>2,Z=Z*matker((H[p]-a[p]*matid(r))*Z)));
    verify(matsize(Z)[2]==2);
    for(k=1,mx,verify(H[k]*Z==a[k]*Z));
    print("full system ",j,", joint kernel dimension 2")
  );
  X=vecextract(V,K);C=vecextract(A,K);D=vecextract(B,K);
  for(l=0,3,
    Z=lift(matker(Mod(X,2)));d=matsize(Z)[2];
    verify(d==[12,5,1,0][l+1]);
    print("step ",l,", kernel dimension ",d,", minimum v2 of character difference ",valuation(C-D,2));
    verify(valuation(C-D,2)==2);
    if(!d,break);
    E0=Set(matindexrank(Mod(Z,2))[1]);
    P0=select(i->!setsearch(E0,i),[1..g]);
    Y=concat(vecextract(matid(g),P0),Z/2);
    X=X*Y;C=C*Y;D=D*Y;
    verify(denominator(X)==1 && denominator(C)==1 && denominator(D)==1)
  );
  piv=Vec(matindexrank(Mod(X,2))[1]);verify(#piv==g);
  m0=vecextract(X,piv,[1..g]);V0=vecextract(V,piv,[1..mx]);
  Y=m0^-1*V0;
  verify(denominator(Y)==1 && X*Y==V && C*Y==A && D*Y==B);
  h=mathnf(Y);sf=matsnf(h,4);
  verify(valuation(matdet(h),2)==18);
  verify(sf==[8,4,4,4,4,2,2,2,2,2,2,2]);
  print("nontrivial Smith factors of first ",mx," operators in the saturated basis ",sf);
  print("saturated character difference ",C-D);
  print("PASS")
}
quit
