# Johari--Niroomand: exact verification over prime fields and Q.   (one shared GAP library)
# The notebook writes a small header before this file. It sets
#   PCHAR F TASK CLASS_C DIM_N KMAX HMAX NONSTANDARD T_VALUES MAX_COVER_DIM HIGHER_METHOD ISO_METHOD
# All coordinates are rows. One shared linear-algebra engine for all tests.
SizeScreen([4096,40]);
OnBreak := function() Print("ERROR|GAP break\n"); FORCE_QUIT_GAP(1); end;
JN_Check := function(b,msg) if not b then Error(msg); fi; end;
# Packages are loaded once, before any function below is read, so GAP prints no
# "Unbound global variable" warnings. Models and witnesses do not need them.
JN_SOPHUS := false;;
if LoadPackage("liealgdb")=fail then JN_Check(not (TASK in ["census","higher"]),"install LieAlgDB");
else JN_SOPHUS:=LoadPackage("sophus")<>fail; fi;
JN_ZeroRow := n -> List([1..n],i->Zero(F));
JN_UnitRows := n -> IdentityMat(n,F);
JN_SpanRows := function(rows,n) if Length(rows)=0 then return []; fi; return BaseMat(rows); end;
JN_RankRows := function(rows) if Length(rows)=0 then return 0; fi; return RankMat(rows); end;
# Kernel of row map to coordinate space, retaining the full kernel for zero maps.
JN_KerRows := function(rows,n) if Length(rows)=0 then return []; fi; if n=0 then return JN_UnitRows(Length(rows)); fi; return NullspaceMat(rows); end;
JN_Make := function(n,rels)
 local b,r,i,j,k;
 b:=List([1..n],i->List([1..n],j->JN_ZeroRow(n)));
 for r in rels do i:=r[1]; j:=r[2]; k:=r[3]; b[i][j][k]:=b[i][j][k]+r[4]*One(F); b[j][i][k]:=-b[i][j][k]; od;
 return rec(n:=n,b:=b);
end;
JN_Br := function(A,u,v)
 local i,j,w; w:=JN_ZeroRow(A.n);
 for i in [1..A.n] do if u[i]<>Zero(F) then for j in [1..A.n] do if v[j]<>Zero(F) then w:=w+u[i]*v[j]*A.b[i][j]; fi; od; fi; od; return w;
end;
JN_Comm := function(A,U,V) return JN_SpanRows(Concatenation(List(U,u->List(V,v->JN_Br(A,u,v)))),A.n); end;
JN_LC := function(A)
 local series,W; series:=[JN_UnitRows(A.n)];
 repeat W:=JN_Comm(A,Last(series),series[1]); JN_Check(Length(W)<Length(Last(series)),"lower series did not descend"); Add(series,W); until Length(W)=0; return series;
end;
# Rows of a map into V/W: annihilator of W gives quotient coordinates.
JN_Ann := function(W,n) if Length(W)=0 then return JN_UnitRows(n); fi; return NullspaceMat(TransposedMat(W)); end;
JN_UC := function(A,t)
 local W,i,N,R,U,u; W:=[]; U:=JN_UnitRows(A.n);
 for i in [1..t] do N:=JN_Ann(W,A.n); if Length(N)=0 then W:=U; else
 R:=List(A.b,row->Concatenation(row*TransposedMat(N))); W:=JN_KerRows(R,A.n*Length(N)); fi; od; return W;
end;
JN_Jacobi := function(A)
 local i,j,k,U; U:=JN_UnitRows(A.n);
 for i in [1..A.n] do JN_Check(IsZero(A.b[i][i]),"alternation"); for j in [i+1..A.n] do JN_Check(A.b[i][j]=-A.b[j][i],"skew"); for k in [j+1..A.n] do JN_Check(IsZero(JN_Br(A,A.b[i][j],U[k])+JN_Br(A,A.b[j][k],U[i])+JN_Br(A,A.b[k][i],U[j])),"JN_Jacobi"); od; od; od;
end;
JN_Rel := function(A)
 local r,i,j,k; r:=[]; for i in [1..A.n] do for j in [i+1..A.n] do for k in [1..A.n] do if A.b[i][j][k]<>Zero(F) then Add(r,[i,j,k,A.b[i][j][k]]); fi; od; od; od; return r;
end;
JN_Factor := function(c,kind)
 local r; r:=List([2..c],i->[1,i,i+1,1]); if kind=2 then JN_Check(c>=4,"nonstandard requires c>=4"); Add(r,[2,3,c+1,1]); fi; return JN_Make(c+1,r);
end;
JN_Family := function(I,f,k,h)
 local r,n,j; r:=JN_Rel(I); n:=I.n;
 if f=2 or f=4 then n:=n+1; Add(r,[2,n,I.n,1]); fi;
 if f>=3 then for j in [1..k] do Add(r,[n+1,n+2,I.n,1]); n:=n+2; od; fi;
 return JN_Make(n+h,r);
end;
# Change to an adapted basis: x,y generate, v=[x,w] is the last basis vector.
JN_Adapt := function(A)
 local l,c,D,w,x,y,v,U,u,P,r,i,j,k,a;
 l:=JN_LC(A); c:=Length(l)-1; D:=l[2]; JN_Check(A.n=c+1 and c>=3,"maximal class");
 w:=First(l[c-1],u->JN_RankRows(Concatenation(l[c],[u]))>1);
 U:=JN_UnitRows(A.n); x:=First(U,u->not IsZero(JN_Br(A,u,w))); v:=JN_Br(A,x,w);
 y:=First(U,u->JN_RankRows(Concatenation(D,[x,u]))=A.n);
 k:=PositionProperty(v,a->a<>Zero(F)); y:=y-(JN_Br(A,y,w)[k]/v[k])*x;
 P:=[x,y,v]; for u in D do if JN_RankRows(Concatenation(P,[u]))>Length(P) then Add(P,u); fi; od;
 Remove(P,3); Add(P,v); JN_Check(JN_RankRows(P)=A.n,"adapted basis");
 r:=[]; for i in [1..A.n] do for j in [i+1..A.n] do a:=SolutionMat(P,JN_Br(A,P[i],P[j])); for k in [1..A.n] do if a[k]<>Zero(F) then Add(r,[i,j,k,a[k]]); fi; od; od; od;
 return JN_Make(A.n,r);
end;
JN_QuotLast := function(A)
 local n; n:=A.n; return JN_Make(n-1,Filtered(JN_Rel(A),r->r[1]<n and r[2]<n and r[3]<n));
end;
# CE image, exact native GAP rank. The same image is used for epicenter.
JN_Wedge := function(u,v,pairs) return List(pairs,ij->u[ij[1]]*v[ij[2]]-u[ij[2]]*v[ij[1]]); end;
JN_Homology := function(A,epi)
 local U,pairs,rows,i,j,k,R,B,N,Z,tests,dimM,dimE,EB;
 U:=JN_UnitRows(A.n); pairs:=Combinations([1..A.n],2); rows:=[];
 for i in [1..A.n] do for j in [i+1..A.n] do for k in [j+1..A.n] do
 R:=JN_Wedge(A.b[i][j],U[k],pairs)-JN_Wedge(A.b[i][k],U[j],pairs)+JN_Wedge(A.b[j][k],U[i],pairs);
 if not IsZero(R) then JN_Check(IsZero(Sum([1..Length(pairs)],a->R[a]*A.b[pairs[a][1]][pairs[a][2]])),"d2*d3"); Add(rows,R); fi;
 od; od; od;
 B:=JN_SpanRows(rows,Length(pairs)); dimM:=Length(pairs)-Length(JN_LC(A)[2])-Length(B); dimE:=-1; EB:=[];
 if epi then N:=JN_Ann(B,Length(pairs)); Z:=JN_UC(A,1); tests:=List(Z,z->Concatenation(List(U,u->JN_Wedge(z,u,pairs)*TransposedMat(N)))); EB:=List(JN_KerRows(tests,A.n*Length(N)),u->u*Z); dimE:=Length(EB); fi;
 return [dimM,dimE,EB];
end;
JN_CentDerived := function(A,D) return A.n-JN_RankRows(List(JN_UnitRows(A.n),u->Concatenation(List(D,v->JN_Br(A,u,v))))); end;
JN_BoundMC := function(d) if PCHAR=2 then return d-1; fi; return QuoInt(d+1,2); end;
JN_Expected := function(c,f,k,h,a,b)
 local q,s,z; q:=0; if f=2 then q:=1; elif f=3 then q:=2*k; elif f=4 then q:=2*k+1; fi;
 s:=c+1+q; if f=1 then z:=a; elif f=2 then z:=a+2; else z:=b+2*q+Binomial(q,2)-1; fi;
 return z+h*(s-c+1)+Binomial(h,2);
end;
# Four computational stages use the same functions; stage 1+2+3 run together per model.
JN_RunModel := function(I,kind,c,f,k,h,mi,mq,ie)
 local A,l,z,z2,e,m,bound,q,s,j,cd,ud;
 A:=JN_Family(I,f,k,h); JN_Jacobi(A); l:=JN_LC(A); z:=JN_UC(A,1); z2:=JN_UC(A,2); s:=A.n-h;
 JN_Check(Length(l)=c+1 and Length(l[2])=c-1 and Length(z)=h+1 and Length(z2)=A.n-c+1,"structure");
 for j in [2..c] do JN_Check(Length(l[j])=c-j+1,"lower central series"); od;
 ud:=[Length(z),Length(z2)]; for j in [3..c-1] do Add(ud,Length(JN_UC(A,j))); od; Add(ud,Length(JN_UC(A,c)));
 for j in [2..c-1] do JN_Check(ud[j]=j+A.n-c-1,"upper central series"); od; JN_Check(ud[c]=A.n,"upper central series terminal");
 m:=JN_Homology(A,true); if m[2]>0 then JN_Check(m[2]=1 and JN_RankRows(Concatenation(m[3],[JN_UnitRows(A.n)[c+1]]))=1,"exterior center line"); fi; e:=JN_Expected(c,f,k,h,mi,mq); bound:=JN_Expected(c,f,k,h,JN_BoundMC(c+1),JN_BoundMC(c));
 JN_Check(m[1]=e and m[1]<=bound,"multiplier or bound");
 if kind=1 then JN_Check(mi=QuoInt(c+2,2) and mq=QuoInt(c+1,2),"filiform multiplier"); if f<=2 then JN_Check(m[2]=0,"capable"); else JN_Check(m[2]=1,"noncapable"); fi; elif f>=3 then JN_Check(m[2]=1,"central product epicenter"); fi;
 cd:=JN_CentDerived(A,l[2]); if kind=1 then JN_Check(cd=A.n-1,"standard centralizer"); elif kind=2 then JN_Check(cd=A.n-2,"nonstandard centralizer"); fi;
 if f=1 then JN_Check(m[2]=ie,"stem transfer"); fi; if f=2 and ie>0 then JN_Check(m[2]=1,"S2 necessary capability condition"); fi;
 Print("MODEL|",kind,"|",c,"|",f,"|",k,"|",h,"|",A.n,"|",Length(z),"|",Length(z2),"|",cd,"|",m[1],"|",e,"|",bound,"|",m[2],"\n");
 Print("SERIES|",kind,"|",c,"|",f,"|",k,"|",h,"|",JoinStringsWithSeparator(List(l,w->String(Length(w))),","),"|",JoinStringsWithSeparator(List(ud,String),","),"\n"); return m[2];
end;
# Explicit higher-capability witness. JN_Check the natural quotient map, not dimensions alone.
JN_Witness := function(c,f,h,t)
 local L,r,n,b,j,i,start,E,U,Z,keep,drop,proj,a,v,ix;
 L:=JN_Family(JN_Factor(c,1),f,0,h); n:=c+t+1; r:=List([2..c+t],i->[1,i,i+1,1]);
 keep:=[1..c+1];
 if f=2 then n:=n+1; Add(keep,n); for i in [2..t+2] do Add(r,[i,n,i+c-1,1]); od; fi;
 for j in [1..h] do start:=n+1; Add(keep,start); for i in [start..start+t-1] do Add(r,[1,i,i+1,1]); od; n:=n+t+1; od;
 E:=JN_Make(n,r); JN_Jacobi(E); Z:=JN_UC(E,t); drop:=Difference([1..n],keep); U:=JN_UnitRows(n);
 JN_Check(Length(Z)=Length(drop) and JN_RankRows(Concatenation(Z,U{drop}))=Length(drop),"witness kernel");
 proj:=v->v{keep}; for i in [1..n] do for j in [i+1..n] do a:=Position(keep,i); b:=Position(keep,j); v:=proj(E.b[i][j]); if a=fail or b=fail then JN_Check(IsZero(v),"quotient ideal"); else JN_Check(v=L.b[a][b],"quotient brackets"); fi; od; od;
 Print("WITNESS|",c,"|",f,"|",h,"|",t,"|",n,"|",Length(Z),"|",L.n,"\n");
end;
# GAP's catalogue is independent evidence, restricted to documented identification range.
JN_AsGap := function(A)
 local tab,i,j; tab:=EmptySCTable(A.n,Zero(F),"antisymmetric");
 for i in [1..A.n] do for j in [i+1..A.n] do SetEntrySCTable(tab,i,j,Concatenation(List(Filtered([1..A.n],k->A.b[i][j][k]<>Zero(F)),k->[A.b[i][j][k],k]))); od; od;
 return LieAlgebraByStructureConstants(F,tab);
end;
JN_FromGap := function(L)
 local B,V,n,r,i,j,k,a; B:=Basis(L); V:=BasisVectors(B); n:=Dimension(L); r:=[];
 for i in [1..n] do for j in [i+1..n] do a:=Coefficients(B,V[i]*V[j]); for k in [1..n] do if a[k]<>Zero(F) then Add(r,[i,j,k,a[k]]); fi; od; od; od; return JN_Make(n,r);
end;
# Use catalogue indices as stable identifiers within a field, dimension and package version.
# Never apply LieAlgebraIdentification's map to elements of an unrelated family.
JN_Name := function(L)
 local id;
 if Dimension(L)>6 then return "index-only"; fi;
 id:=LieAlgebraIdentification(L); JN_Check(id<>fail and IsBound(id.name),"catalogue identification unavailable"); return id.name;
end;
# ISO_METHOD: "name"   LieAlgDB identification names (dimension <= 6)
#             "sophus" Sophus AreIsomorphicNilpotentLieAlgebras
#             "both"   names, cross-checked against Sophus (the two must agree)
#             "map"    explicit bracket-preserving maps (dimension 8 over GF(2)); Sophus is used only for the factor test
JN_Iso := function(L,K)
 local byname;
 if Dimension(L)<>Dimension(K) or Dimension(LieCenter(L))<>Dimension(LieCenter(K)) then return false; fi;
 if Dimension(L)>6 or ISO_METHOD in ["sophus","map"] then
  JN_Check(JN_SOPHUS,"Sophus required for this isomorphism test");
  return AreIsomorphicNilpotentLieAlgebras(L,K);
 fi;
 byname:=JN_Name(L)=JN_Name(K);
 if ISO_METHOD="both" then
  JN_Check(JN_SOPHUS,"Sophus required for the cross-check");
  JN_Check(AreIsomorphicNilpotentLieAlgebras(L,K)=byname,"LieAlgDB name and Sophus disagree");
 fi;
 return byname;
end;
JN_Eligible := function(A,c)
 local l; l:=JN_LC(A); return Length(l)=c+1 and Length(l[2])=c-1 and Length(JN_UC(A,2))=A.n-c+1;
end;
JN_Scope := function(n)
 return PCHAR<>0 and (n<=6 or (n=7 and PCHAR in [2,3,5]) or (n in [8,9] and PCHAR=2));
end;
JN_SetupCatalogue := function(n)
 JN_Check(JN_Scope(n),"catalogue scope");
 Print("PACKAGE|LieAlgDB|",PackageInfo("liealgdb")[1].Version,"\n");
 if JN_SOPHUS then Print("PACKAGE|Sophus|",PackageInfo("sophus")[1].Version,"\n"); fi;
end;
JN_RelText := function(A)
 local r;
 r:=JN_Rel(A);
 if Length(r)=0 then return "zero"; fi;
 return JoinStringsWithSeparator(List(r,a->JoinStringsWithSeparator([String(a[1]),String(a[2]),String(a[3]),String(IntFFE(a[4]))],",")),";");
end;
JN_BasisText := function(B)
 if Length(B)=0 then return "zero"; fi;
 # Coefficients in the catalogue basis, written as integers over a prime field.
 return JoinStringsWithSeparator(List(B,u->JoinStringsWithSeparator(List(u,x->String(IntFFE(x))),",")),";");
end;
D8Map:=function(A,T,c,x,y)
 local U,R,S,i,j,k,w,v,B,extend,M,all;
 U:=IdentityMat(8,F); R:=[U[1],U[2]]; S:=[x,y];
 i:=1;
 while i<=Length(R) do
 for j in [1..i-1] do
 w:=JN_Br(A,R[j],R[i]); v:=JN_Br(T,S[j],S[i]);
 if RankMat(Concatenation(R,[w]))>Length(R) then
 Add(R,w); Add(S,v); if RankMat(S)<Length(S) then return fail; fi;
 elif SolutionMat(R,w)*S<>v then return fail; fi;
 od; i:=i+1; od;
 JN_Check(Length(R)=c+1,"factor generators");
 B:=List(U{[1..c+1]},a->SolutionMat(R,a)*S);
 all:=Concatenation(U,Tuples(AsList(F),8));
 extend:=function(P)
 local z,h,l,ok,sol;
 h:=Length(P)+1; if h=9 then return P; fi;
 for z in all do
 if RankMat(Concatenation(P,[z]))=h then
 ok:=true;
 for l in [1..h-1] do
 if JN_Br(T,P[l],z)<>A.b[l][h]{[1..h-1]}*P then ok:=false; break; fi;
 od;
 if ok then sol:=extend(Concatenation(P,[z])); if sol<>fail then return sol; fi; fi;
 fi; od;
 return fail;
 end;
 M:=extend(B);
 if M<>fail then
 JN_Check(RankMat(M)=8,"map rank");
 for i in [1..8] do for j in [1..8] do JN_Check(A.b[i][j]*M=JN_Br(T,M[i],M[j]),"map bracket"); od; od;
 fi;
 return M;
end;
D8Find:=function(A,c,actual,models,idx,q,mm)
 local U,x,y,pair,M,choices,H,T,rem;
 U:=IdentityMat(8,F); H:=Length(JN_UC(A,1));
 rem:=Filtered(actual,p->not p[1] in models and p[3]=mm[1] and p[4]=mm[2] and Length(JN_UC(p[5],1))=H);
 choices:=[U[1],U[2],U[1]+U[2]];
 if c=5 then choices:=Concatenation(List(Tuples(AsList(F),3),z->List(choices,v->v+z*U{[5..7]}))); fi;
 for x in choices do for y in choices do if x<>y then
 for pair in rem do
 T:=pair[5]; M:=D8Map(A,T,c,x,y);
 if M<>fail then
 Print("MAP8|",c,"|",idx,"|",q,"|",pair[1],"|",JN_RelText(A),"|",JN_BasisText(M),"\n");
 return [pair]; fi;
 od; fi; od; od;
 Print("NEED|",c,"|",idx,"|",q,"|",JN_RelText(A),"\n");
 return [];
end;

# Catalogue census: enumerate AllNilpotentLieAlgebras(F,n), keep the members of C(n,c), and match
# every constructed model S_f(I,k,h) to exactly one retained catalogue entry.
JN_Census := function(c,n)
 local factors,actual,models,I,A,L,f,k,h,s,q,id,standard,explicit,isstandard,idx,records,j,hit,cat,facCat,G,mm,mi,mq,bound,method,lc;
 JN_SetupCatalogue(n); JN_Check(n>=c+1,"catalogue scope");
 JN_Check(ISO_METHOD in ["name","sophus","both","map"],"ISO_METHOD");
 JN_Check(JN_SOPHUS or (n<=6 and ISO_METHOD="name"),"install Sophus for this isomorphism test");
 JN_Check(n<=6 or ISO_METHOD in ["sophus","map"],"identification by name exists only up to dimension six");
 JN_Check(ISO_METHOD<>"map" or (n=8 and PCHAR=2),"explicit maps are implemented for dimension 8 over GF(2)");
 method:=First([["name","LieAlgDB-name"],["sophus","Sophus-isomorphism"],["both","LieAlgDB-name+Sophus"],["map","GF2-explicit-map"]],x->x[1]=ISO_METHOD)[2];
 Print("ISOMETHOD|",c,"|",n,"|",method,"\n");
 factors:=[]; facCat:=AllNilpotentLieAlgebras(F,c+1); j:=0;
 for L in facCat do j:=j+1; A:=JN_FromGap(L); if Length(JN_LC(A))=c+1 then Add(factors,[JN_Adapt(A),L,j]); fi; od;
 JN_Check(j=NrNilpotentLieAlgebras(F,c+1),"factor enumeration incomplete");
 actual:=[]; cat:=AllNilpotentLieAlgebras(F,n); j:=0;
 for L in cat do j:=j+1; A:=JN_FromGap(L); lc:=JN_LC(A); Print("VISIT|",j,"|",Length(lc)-1,"|",Length(lc[2]),"\n");
 if JN_Eligible(A,c) then
 id:=Concatenation("LA",String(n),"_",String(j)); Print("CANDIDATE|",c,"|",n,"|",id,"\n");
 mm:=JN_Homology(A,true); Add(actual,[id,L,mm[1],mm[2],A]);
 Print("CATINV|",c,"|",n,"|",id,"|",JN_Name(L),"|",Length(JN_UC(A,1)),"|",Length(JN_UC(A,2)),"|",mm[1],"|",mm[2],"|",JN_BasisText(mm[3]),"|",mm[2]=0,"|",JN_RelText(A),"\n");
 fi; od;
 JN_Check(j=NrNilpotentLieAlgebras(F,n),"catalogue enumeration incomplete");
 Print("SCAN|",c,"|",n,"|",j,"|",NrNilpotentLieAlgebras(F,n),"\n");
 models:=[]; explicit:=[]; records:=[]; standard:=JN_AsGap(JN_Factor(c,1));
 for idx in [1..Length(factors)] do I:=factors[idx][1]; isstandard:=JN_Iso(factors[idx][2],standard);
 id:=Concatenation("LA",String(c+1),"_",String(factors[idx][3]));
 Print("FACTORID|",c,"|",n,"|",idx,"|",id,"|",isstandard,"\n");
 mi:=JN_Homology(I,false)[1]; mq:=JN_Homology(JN_QuotLast(I),false)[1];
 for s in [c+1..n] do q:=s-c-1; h:=n-s; k:=0;
 if q=0 then f:=1; elif q=1 then f:=2; elif q mod 2=0 then f:=3; k:=QuoInt(q,2); else f:=4; k:=QuoInt(q-1,2); fi;
 A:=JN_Family(I,f,k,h); JN_Jacobi(A); JN_Check(JN_Eligible(A,c),"constructed model not eligible");
 mm:=JN_Homology(A,true);
 if ISO_METHOD="map" then hit:=D8Find(A,c,actual,models,idx,q,mm);
 else G:=JN_AsGap(A); hit:=Filtered(actual,pair->JN_Iso(G,pair[2])); fi;
 JN_Check(Length(hit)=1,"model must match exactly one catalogue member"); id:=hit[1][1];
 JN_Check(mm[1]=hit[1][3] and mm[2]=hit[1][4],"matched candidate invariants differ"); bound:=JN_Expected(c,f,k,h,JN_BoundMC(c+1),JN_BoundMC(c));
 JN_Check(mm[1]=JN_Expected(c,f,k,h,mi,mq) and mm[1]<=bound,"catalogue model multiplier or bound");
 if isstandard then JN_Check((mm[2]=0)=(f<=2),"standard capability"); fi;
 if f>=3 then JN_Check(mm[2]=1,"central product epicenter"); fi;
 Add(models,id); if isstandard then Add(explicit,id); fi; Add(records,[id,isstandard,idx,f,k,h]);
 od; od;
 for id in records do Print("MATCH|",c,"|",n,"|",id[1],"|",id[2],"|",id[3],"|",id[4],"|",id[5],"|",id[6],"\n"); od;
 JN_Check(Length(Set(models))=Length(models),"duplicate theoretical models");
 JN_Check(Set(List(actual,a->a[1]))=Set(models),"catalogue matching incomplete");
 JN_Check(Length(explicit)=n-c and Length(actual)=Length(factors)*(n-c),"census count");
 Print("CENSUS|",c,"|",n,"|",Length(factors),"|",Length(actual),"|",Length(models),"|",Length(explicit),"\n");
end;
# Higher epicenters, method "sophus".
# A minimal free presentation F/R has R <= [F,F]. Iterated Sophus covers
# realize F/[R,_t F]; the image of Z_t of the iterated cover is Z_t^*(L).
# This computes the actual ideal, not just a higher-capability witness.
# Z_t(E) is computed from generators only: if [x,g] lies in Z_{t-1}(E) for a generating set g, it lies there for all of E.
JN_GeneratorUC := function(E,t)
 local B,V,d,D,P,G,i,j,M,W,N,R,U;
 B:=Basis(E); V:=BasisVectors(B); d:=Length(V); U:=JN_UnitRows(d);
 D:=List(BasisVectors(Basis(LieDerivedSubalgebra(E))),x->Coefficients(B,x));
 P:=TransposedMat(JN_Ann(D,d)); G:=[];
 for i in [1..d] do
  if RankMat(P{Concatenation(G,[i])})>Length(G) then Add(G,i); fi;
  if Length(G)=d-Length(D) then break; fi;
 od;
 JN_Check(Length(G)+Length(D)=d,"generator rank");
 M:=List(G,j->List(V,x->Coefficients(B,x*V[j])));
 W:=[];
 for i in [1..t] do
  N:=JN_Ann(W,d); if Length(N)=0 then return U; fi;
  R:=List(M,m->m*TransposedMat(N));
  W:=JN_KerRows(List([1..d],j->Concatenation(List(R,m->m[j]))),Length(G)*Length(N));
 od;
 return W;
end;
JN_HigherSophus := function(L,A,c,n,id)
 local E,C,maps,phi,t,j,Z,rows,u,v,B,ordinary,base,stopped,prev;
 E:=L; maps:=[]; ordinary:=JN_Homology(A,true); base:=Basis(L); stopped:=false; prev:=[];
 for t in [1..Maximum(T_VALUES)] do
 if Dimension(E)>MAX_COVER_DIM then stopped:=true; fi;
 if stopped then
 if t in T_VALUES then Print("HIGHER|",c,"|",n,"|",id,"|",t,"|unresolved|NA|NA|NA|cover-size-limit\n"); fi;
 else
 C:=LieCover(E); phi:=CoverHomomorphism(C);
 JN_Check(Dimension(Range(phi))=Dimension(E),"cover range");
 JN_Check(Dimension(LieMultiplicator(C))=Dimension(C)-Dimension(E),"cover kernel dimension");
 JN_Check(Dimension(LieMultiplicator(C))=Dimension(Kernel(phi)),"cover kernel dimension differs");
 JN_Check(IsSubspace(LieCenter(C),Kernel(phi)) and IsSubspace(LieDerivedSubalgebra(C),Kernel(phi)),"cover is not stem central");
 if t=1 then JN_Check(Dimension(Kernel(phi))=ordinary[1],"cover multiplier cross-check"); fi;
 Add(maps,phi); E:=C;
 if Dimension(E)>MAX_COVER_DIM then
 stopped:=true;
 if t in T_VALUES then Print("HIGHER|",c,"|",n,"|",id,"|",t,"|unresolved|NA|NA|NA|cover-dimension-exceeded\n"); fi;
 elif t in T_VALUES or t=1 then
 Z:=JN_GeneratorUC(E,t); B:=BasisVectors(Basis(E)); rows:=[];
 for u in Z do v:=Sum([1..Length(B)],j->u[j]*B[j]);
 for j in Reversed([1..Length(maps)]) do v:=Image(maps[j],v); od;
 Add(rows,Coefficients(base,v)); od;
 rows:=JN_SpanRows(rows,n);
 JN_Check(JN_RankRows(Concatenation(rows,prev))=Length(rows),"higher epicenter nesting"); prev:=rows;
 if t=1 then JN_Check(Length(rows)=ordinary[2] and JN_RankRows(Concatenation(rows,ordinary[3]))=ordinary[2],"ordinary epicenter cross-check"); fi;
 if t in T_VALUES then Print("HIGHER|",c,"|",n,"|",id,"|",t,"|computed|",Length(rows),"|",JN_BasisText(rows),"|",Length(rows)=0,"|",Dimension(E),"\n"); fi;
 fi;
 fi;
 od;
end;
# Sparse alternating pairs, with Jacobi boundaries as relations.
LCadd:=function(r,i,a)
 local j;
 if IsZero(a) then return; fi;
 j:=PositionProperty(r,x->x[1]=i);
 if j=fail then Add(r,[i,a]); else
 r[j][2]:=r[j][2]+a; if IsZero(r[j][2]) then Remove(r,j); fi; fi;
end;
LCw:=function(r,b,k,d)
 local x,i;
 for x in b do i:=x[1];
 if i<k then LCadd(r,(i-1)*d+k,x[2]); elif i>k then LCadd(r,(k-1)*d+i,-x[2]); fi; od;
end;
LCreduce:=function(r,P)
 local i,a,x,j;
 while true do
 j:=PositionProperty(r,x->IsBound(P[x[1]])); if j=fail then return; fi;
 i:=r[j][1]; a:=r[j][2]; Remove(r,j);
 for x in P[i] do LCadd(r,x[1],a*x[2]); od;
 od;
end;
LCstep:=function(B,g,t)
 local d,P,i,j,k,r,a,h,x,m,l,Y,Q,U,V,R,W,N,M,D,T,G,b,y,idx,pair,vec,all,zero;
 d:=Length(B); P:=[]; zero:=Zero(F);
 # Include every nonzero boundary, since at least one of its brackets is nonzero.
 for i in [1..d] do for j in [i+1..d] do if Length(B[i][j])>0 then
 for k in [1..d] do if k<>i and k<>j then
 r:=[]; LCw(r,B[i][j],k,d); LCw(r,B[j][k],i,d); LCw(r,B[k][i],j,d);
 LCreduce(r,P);
 if Length(r)>0 then Sort(r); x:=Remove(r); P[x[1]]:=List(r,y->[y[1],-y[2]/x[2]]); fi;
 fi; od; fi; od; od;
 U:=IdentityMat(d,F); Q:=U{[1..g]}; idx:=[]; m:=g;
 for i in [1..d] do for j in [i+1..d] do h:=(i-1)*d+j;
 if not IsBound(P[h]) then
 m:=m+1; idx[h]:=m;
 vec:=ListWithIdenticalEntries(d,zero); for x in B[i][j] do vec[x[1]]:=x[2]; od; Add(Q,vec);
 fi; od; od;
 JN_Check(RankMat(Q)=d,"cover projection rank");
 pair:=function(i,j)
 local w;
 if i=j then return []; fi;
 w:=[[(Minimum(i,j)-1)*d+Maximum(i,j),SignInt(j-i)*One(F)]];
 LCreduce(w,P); return List(w,x->[idx[x[1]],x[2]]);
 end;
 # Image of the center of this cover. Higher terms lift recursively.
 R:=[]; for i in [1..d] do
 vec:=ListWithIdenticalEntries(g*m,zero);
 for j in [1..g] do for x in pair(i,j) do vec[(j-1)*m+x[1]]:=x[2]; od; od;
 Add(R,vec); od;
 W:=NullspaceMat(R);
 M:=List([1..g],j->List([1..d],function(i)
 local v,x; v:=ListWithIdenticalEntries(d,Zero(F)); for x in B[i][j] do v[x[1]]:=x[2]; od; return v; end));
 for l in [2..t] do
 N:=JN_Ann(W,d); if Length(N)=0 then W:=U; break; fi;
 T:=List(M,b->b*TransposedMat(N));
 W:=NullspaceMat(List([1..d],i->Concatenation(List(T,b->b[i]))));
 od;
 if t=Maximum(T_VALUES) then return [m,W,[],Q]; fi;
 # New basis consists of generators followed by the surviving wedge pairs.
 D:=List([1..m],i->ListWithIdenticalEntries(m,[]));
 Y:=List(Q,v->Filtered([1..d],i->not IsZero(v[i])));
 all:=Filtered([1..m],i->Length(Y[i])>0);
 for i in all do for j in all do if i<j then
 r:=[]; for a in Y[i] do for b in Y[j] do for x in pair(a,b) do LCadd(r,x[1],Q[i][a]*Q[j][b]*x[2]); od; od; od;
 D[i][j]:=r; D[j][i]:=List(r,x->[x[1],-x[2]]);
 vec:=ListWithIdenticalEntries(d,zero); for x in r do vec:=vec+x[2]*Q[x[1]]; od;
 for a in Y[i] do for b in Y[j] do for x in B[a][b] do vec[x[1]]:=vec[x[1]]-Q[i][a]*Q[j][b]*x[2]; od; od; od;
 JN_Check(IsZero(vec),"projection bracket");
 fi; od; od;
 return [m,W,D,Q];
end;
JN_HigherSparse:=function(L,A,c,n,id)
 local H,g,I,U,Q,B,t,S,rows,prev,ord,i,j,x,dim;
 H:=JN_LC(A)[2]; g:=n-Length(H); U:=IdentityMat(n,F);
 I:=Filtered([1..n],i->RankMat(Concatenation(H,[U[i]]))=Length(H));
 JN_Check(Length(I)=Length(H),"coordinate derived ideal");
 I:=Concatenation(Difference([1..n],I),I); Q:=U{I};
 B:=List(I,i->List(I,j->List(Filtered([1..n],k->not IsZero(A.b[i][j][I[k]])),k->[k,A.b[i][j][I[k]]])));
 prev:=[]; ord:=JN_Homology(A,true);
 for t in [1..Maximum(T_VALUES)] do
 S:=LCstep(B,g,t); dim:=S[1];
 rows:=JN_SpanRows(List(S[2],v->v*Q),n);
 if t=1 then
 JN_Check(dim=n+ord[1] and dim=Dimension(LieCover(L)),"Sophus first cover");
 JN_Check(Length(rows)=ord[2] and JN_RankRows(Concatenation(rows,ord[3]))=ord[2],"ordinary");
 fi;
 JN_Check(JN_RankRows(Concatenation(rows,prev))=Length(rows),"nesting"); prev:=rows;
 Print("SPARSE|",c,"|",n,"|",id,"|",t,"|",Length(rows),"|",JN_BasisText(rows),"|",dim,"\n");
 if t in T_VALUES then Print("HIGHER|",c,"|",n,"|",id,"|",t,"|computed|",Length(rows),"|",JN_BasisText(rows),"|",Length(rows)=0,"|",dim,"\n"); fi;
 if t<Maximum(T_VALUES) then Q:=S[4]*Q; B:=S[3]; fi;
 od;
end;
JN_HigherOne := function(L,A,c,n,id)
 if HIGHER_METHOD="sparse" then JN_HigherSparse(L,A,c,n,id); else JN_HigherSophus(L,A,c,n,id); fi;
end;
JN_HigherCensus := function(c,n)
 local L,A,j,id,count;
 JN_Check(HIGHER_METHOD in ["sparse","sophus"],"HIGHER_METHOD");
 JN_SetupCatalogue(n); JN_Check(HIGHER_METHOD="sparse" or JN_SOPHUS,"install Sophus for the direct (covers) method"); Print("HMETHOD|",HIGHER_METHOD,"\n"); j:=0; count:=0;
 for L in AllNilpotentLieAlgebras(F,n) do j:=j+1; A:=JN_FromGap(L);
 if JN_Eligible(A,c) then count:=count+1; id:=Concatenation("LA",String(n),"_",String(j)); JN_HigherOne(L,A,c,n,id); fi;
 od;
 JN_Check(j=NrNilpotentLieAlgebras(F,n),"higher census enumeration incomplete");
 Print("HIGHERSCAN|",c,"|",n,"|",j,"|",count,"\n");
end;
JN_Run := function()
 local c,kind,I,mi,mq,f,k,h,t,n,ks,kinds,counts,A,signature,seen,key,row,ie,he,stemE;
 Print("VERSION|",GAPInfo.Version,"\n");
 if TASK="models" then
 c:=CLASS_C; kinds:=[1]; if c>=4 and NONSTANDARD then Add(kinds,2); fi;
 seen:=[];
 for kind in kinds do I:=JN_Factor(c,kind); row:=JN_Homology(I,true); mi:=row[1]; ie:=row[2]; mq:=JN_Homology(JN_QuotLast(I),false)[1]; Print("FACTOR|",kind,"|",c,"|",mi,"|",mq,"|",ie,"\n");
 for f in [1..4] do ks:=[0]; if f>=3 then ks:=[1..KMAX]; fi; for k in ks do for h in [0..HMAX] do he:=JN_RunModel(I,kind,c,f,k,h,mi,mq,ie); if h=0 then stemE:=he; else JN_Check(he=stemE,"epicenter direct sum transfer"); fi; A:=JN_Family(I,f,k,h); signature:=[A.n,Length(JN_UC(A,1)),JN_CentDerived(A,JN_LC(A)[2])]; JN_Check(not (signature in seen),"sample signature collision"); Add(seen,signature); od; od; od; od;
 # Only complete dimension slices within the selected parameter rectangle are counted as n-c per factor.
 for n in [c+1..c+1+Minimum(HMAX,2*KMAX+1)] do counts:=Length(Filtered(seen,a->a[1]=n)); JN_Check(counts=Length(kinds)*(n-c),"sample enumeration"); Print("COUNT|",c,"|",n,"|",Length(kinds),"|",counts,"\n"); od;
 elif TASK="witness" then for f in [1,2] do for h in [0..HMAX] do for t in T_VALUES do JN_Witness(CLASS_C,f,h,t); od; od; od;
 elif TASK="census" then JN_Census(CLASS_C,DIM_N); elif TASK="higher" then JN_HigherCensus(CLASS_C,DIM_N); else Error("Unknown task"); fi;
 Print("COMPLETE\n");
end;
JN_Run(); QUIT_GAP(0);

