\\ Exact dyadic exceptional point tests. No computation of zeta values.
{
 E=ellinit([1,0,0,-3,1]);
 if(ellglobalred(E)[1]!=34 || ellap(E,2)!=1 || valuation(E.j,2)>=0,error("base curve"));
 F66=ellinit([1,0,0,-45,81]);
 if(ellglobalred(F66)[1]!=66 || ellap(F66,2)!=1,error("companion"));
 P66=4*x^3+F66.b2*x^2+2*F66.b4*x+F66.b6;
 if(P66!=(x-2)*(4*x^2+9*x-162) || valuation(poldisc(P66),11)!=1,error("companion inertial pair"));
 ec=ellisomat(E,0,1)[1]; di=vecsort(vector(#ec,j,ellminimalmodel(ellinit(ec[j])).disc));
 if(di!=[1088,2312,19652,48275138],error("isogeny class"));
 print("34a discriminants ",di,", companion N=66, q=11");
 for(i=1,4,
   d=[1,-4,8,-8][i];
   F=if(d==1,E,ellminimalmodel(elltwist(E,d)));
   G=if(d==1,F,ellminimalmodel(elltwist(F,d)));
   if(G.j!=E.j || ellglobalred(G)[1]!=34 || ellap(G,2)!=1 || F.j!=E.j,error("double twist"));
   s=kronecker(d,-1); t=kronecker(d,5);
   print("D=",d," conductor=",ellglobalred(F)[1]," v2(j)=",valuation(F.j,2)," delta=",-s," U=",5*t-1);
   for(a=1,8,
      n=1+2^(a+1); x=t*5^n-1;
      if(valuation(x-(5*t-1),2)!=a+3 || t*(1+x)-1!=5^n-1,error("weight")))
 );
 print("PASS")
}
quit
