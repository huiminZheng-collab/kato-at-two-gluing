\\ PARI/GP 2.15.5.  gp -q -f -s 256M dual288.gp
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
  \\ Different prime and reversed generating list. Keep only 33 rational basis operators.
  rev=vector(mx,j,mx-j+1);
  idx=matindexrank(Mod(vecextract(V,rev),99991))[2];
  inds=vector(#idx,j,rev[idx[j]]); verify(#inds==g);
  X=vecextract(V,inds);
  \\ The column HNF of X^t is the dual of the saturated coordinate lattice.
  Hdual=mathnf(X~); verify(matsize(Hdual)==[g,g]);
  print("reversed basis ",inds);
  E=ellinit([0,0,0,-1,0]);F=ellinit([0,1,0,-2,0]);
  diff=vector(g,j,if(inds[j]%3,ellak(E,inds[j])-ellak(F,inds[j]),0))~;
  coord=matsolve(Hdual,diff);
  verify(Hdual*coord==diff && valuation(coord,2)==2);
  print("dual HNF v2(det)=",valuation(matdet(Hdual),2)," min v2 of dual coordinates=",valuation(coord,2));
  \\ Construct a saturated witness with difference exactly four times a dyadic unit.
  j0=select(j->valuation(coord[j],2)==2,[1..g])[1];
  z=matsolve(Hdual~,matid(g)[,j0]);
  verify(denominator(X*z)==1 && diff~*z==coord[j0]);
  print("integral operator witness, difference=",diff~*z);
  print("witness coefficients ",z~);
  \\ Determine the order of this witness modulo the original Hecke order.
  rows=Vec(matindexrank(Mod(X,99991))[1]);verify(#rows==g);
  V1=vecextract(V,rows,[1..mx]);
  val=matsolve(mathnf(V1),vecextract(X*z,rows));
  verify(valuation(denominator(val),2)==1);
  print("terms ",apply(j->[inds[j],z[j]],select(j->z[j]!=0,[1..g])));
  print("v2(witness order mod T)=",valuation(denominator(val),2));
  Inv=mathnf(V1)^-1;Y=Inv*V1;
  verify(valuation(V[,5]-V[,29],2)>=1 && valuation(Y[,5]-Y[,29],2)==0);
  a5=ellap(E,5)-ellap(F,5); a29=ellap(E,29)-ellap(F,29);
  verify(a5-a29==8);
  print("short witness (T5-T29)/2, character differences before halving ",[a5,a29],", result ",(a5-a29)/2);
  print("PASS")
}
quit
