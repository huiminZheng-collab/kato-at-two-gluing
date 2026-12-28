\\ Exact PARI 2.15.5 tests.  gp -q -f -s 128M signs.gp
verify(t)=if(!t,error("test failed"));
{
  L=32*9*25;
  bound=L*(1+1/2)*(1+1/3)*(1+1/5)/6;
  verify(bound==2880);
  print("common level ",L,", weight two Sturm bound ",bound);
  sigs=matrix(3,2);
  for(i=1,3,
    w=[1,2,5][i];
    E=ellinit([0,w-1,0,-w,0]);
    N=ellglobalred(E)[1];
    verify(N==[32,96,480][i]);
    M=msinit(N,2);
    for(j=1,2,
      F=if(j==1,E,elltwist(E,-4));
      verify(ellglobalred(F)[1]==N);
      verify(ellap(F,2)==0);
      verify(#nfroots(,4*x^3+F.b2*x^2+2*F.b4*x+F.b6)==3);
      ps=select(p->N%p!=0,[3,5,7,11,13,17,19,23,29,31,37,41,43]);
      H=msfromhecke(M,apply(p->[p,x-ellap(F,p)],ps));
      verify(matsize(H)[2]==2);
      W=msatkinlehner(M,32,H);
      verify(W==matid(2)*ellrootno(F,2));
      sigs[i,j]=W[1,1];
      v=ellan(F,bound);
      depleted=vector(bound,r,if(gcd(r,15)==1,v[r]%4,0));
      if(i==1 && j==1,first=depleted,verify(first==depleted));
      print("w=",w,", twist=",if(j==1,1,-1),", N=",N,", H dimension 2, W32=",W);
    )
  );
  verify(sigs==[-1,-1;1,-1;-1,1]);
  v0=valuation((sigs[1,1]-sigs[2,1])/4/32,2);
  v3=valuation((sigs[1,1]*sigs[1,2]-sigs[3,1]*sigs[3,2])/4,2);
  verify(v0==-6 && v3==-1);
  print("32 vs 96 at l=0, v2=",v0,", required >= -5");
  print("32 vs 480 at l=3, v2=",v3,", required >= -1 (sharp)");
  print("All six odd-depleted systems agree modulo 4 through ",bound);
  print("PASS")
}
quit
