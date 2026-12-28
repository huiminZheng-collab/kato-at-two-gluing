\\ A cyclic cubic mod-4 trace match with visibly different inertia.
check(z)=if(!z,error("failed assertion"));
{
  F=x^3-3*x-1; b=8;
  G=polresultant(y^3-3*y-1,x-y-b*y^2,y);
  D=1-3*b^2-b^3; P=D^3*subst(G,x,x/D);
  check(D==-19*37 && D%8==1 && poldisc(F)==81 && poldisc(G)==81*D^2);
  check(polisirreducible(F)&&polisirreducible(G)&&nfdisc(G)==81);
  check(#polrootsmod(F,19)==3 && valuation(poldisc(G),19)==2);
  H=vector(3,i,ellinit([0,polcoef([F,G,P][i],2),0,polcoef([F,G,P][i],1),polcoef([F,G,P][i],0)]));
  for(i=1,3,
    print([F,G,P][i]," conductor ",ellglobalred(H[i])[1],
      " 2-type ",elllocalred(H[i],2)[1..2]," v19(j) ",valuation(H[i].j,19)));
  check(valuation(H[1].j,19)>=0&&valuation(H[2].j,19)==-2);
  k=0; m=0;
  forprime(p=5,10000,if(D%p,
     A=ellap(H[1],p); B=ellap(H[2],p); C=ellap(H[3],p);
     check((A-C)%4==0 && C==kronecker(D,p)*B); k++;
     if((A-B)%4,m++)));
  print(k," good primes checked, untwisted mismatches ",m,", corrected mismatches 0");
  check(m>0);
  print("PASS")
}
quit
