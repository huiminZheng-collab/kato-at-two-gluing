\\ PARI/GP checks requiring no elldata package.
{
  E=ellinit([1,0,1,4,-6]); R=[1,-1];
  if(E.disc!=-21952 || ellorder(E,R)!=2,error("14a source"));
  Q=ellminimalmodel(ellinit(ellisogeny(E,R,1)));
  if(Q.disc!=941192 || Q[1..5]!=[1,0,1,-36,-70],error("14a quotient"));
  print("14a1 -> 14a2: ",E.disc," -> ",Q.disc,", ",Q[1..5]);
  A=ellinit([1,1,1,0,0]); P=[0,0];
  if(A.disc!=-15 || ellorder(A,P)!=4,error("15a source"));
  B=ellminimalmodel(ellinit(ellisogeny(A,P,1)));
  if(B.disc!=50625 || B[1..5]!=[1,1,1,-10,-10],error("15a quotient"));
  print("15a8 -> 15a1: ",A.disc," -> ",B.disc,", ",B[1..5]);
  print("PASS")
}
quit
