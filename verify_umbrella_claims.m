%% ============ KPL-RSM-UMBRELLA-VERIFICATION-SUITE =====================
%  Paper: Karimi Pattern-Learning Reverse Solving Method: 
%         A General-Purpose Architecture for Combinatorial Optimization
%  Author: Mohsen Karimi (ORCID: 0009-0004-1055-8267)
%  Requirements: MATLAB R2016b or later (No toolboxes required).
%  This script is self-contained and has no local functions.
%  
%  Reproduces all numerical claims in the umbrella paper.
%  Checks:
%   A) Field construction gates (primitivity, trace binary)
%   B) Kloosterman value set == Lachaud-Wolfmann theorem, n=2..12
%   C) Nonlinearity: direct Walsh vs closed form, n=2..8
%   D) Walsh spectrum formula vs direct computation
%   E) Full DDT census {0,4,q}, unique constant direction (1,1)
%   F) Mobius counterexample: NL(x)=0 vs NL(1/x)=q/2-sqrt(q)
%   G) Comparison table values (covering bound, inverse NL)
%   H) Algebraic degree = n-1
%  Self-contained. Base MATLAB only. No local functions.
clear; clc; tic; format compact;

pp = zeros(1,16);
pp(2)=7; pp(3)=11; pp(4)=19; pp(5)=37; pp(6)=67; pp(7)=131; pp(8)=285;
pp(9)=529; pp(10)=1033; pp(11)=2053; pp(12)=4179;

SUM = [];

fprintf('========== KPL-RSM UMBRELLA PAPER VERIFICATION SUITE ==========\n\n');

for n = 2:8
  q=2^n; qm=q-1; red=pp(n);
  fprintf('--- GF(2^%d), q=%d ---\n',n,q);

  % A) Field gates
  expt=zeros(1,qm); v=1;
  for k=1:qm, expt(k)=v; v=2*v; if v>=q, v=bitxor(v,red); end; end
  assert(v==1 && numel(unique(expt))==qm,'modulus not primitive');
  logt=zeros(1,q); logt(expt+1)=0:qm-1;
  nz=expt+1; Lg=logt(nz);
  M=zeros(q,q); M(nz,nz)=expt(mod(Lg(:)+Lg(:).',qm)+1);
  INV=zeros(1,q); INV(nz)=expt(mod(-Lg,qm)+1);
  SQ=zeros(1,q); for x=1:q-1, SQ(x+1)=M(x+1,x+1); end
  TR=zeros(1,q);
  for x=1:q-1
    y=x; t=x; for i=2:n, y=M(y+1,y+1); t=bitxor(t,y); end; TR(x+1)=t;
  end
  assert(all(TR==0|TR==1),'trace not binary');
  mul=@(a,b) M(a+1,b+1);
  vmul=@(a,b) M(sub2ind([q q],a+1,b+1));
  xs=0:q-1; xs2=SQ(xs+1);
  CHI=1-2*TR(M+1);
  fprintf('A) field gates OK\n');

  % Kloosterman sums
  ys=1:q-1; iy=INV(ys+1); sy=1-2*TR(ys+1);
  K=zeros(1,q); K(1)=-1;
  for lam=1:q-1
    K(lam+1)=sum((1-2*TR(vmul(repmat(lam,1,q-1),iy)+1)).*sy);
  end
  Kmax=max(K); Kmin=min(K);

  % B) Kloosterman value set
  B=2*sqrt(q); vv=-floor(B):floor(B);
  cand=vv(mod(vv,4)==3 & abs(vv)<B);
  LWok=isequal(sort(unique(K)),sort(cand));
  fprintf('B) Kloosterman value set == LW theorem : %d\n',LWok);

  % Admissible parameters
  adm=[]; for s=1:q-1, if TR(s+1)==1, adm(end+1)=s; end; end
  nAdm=numel(adm);
  fprintf('   admissible s = %d (expect %d)\n',nAdm,q/2);

  % E) DDT census
  hist=zeros(1,q+1); nConst=0; constOK=true;
  for ib=1:nAdm
    s=adm(ib);
    D=bitxor(bitxor(xs2,xs),s);
    if any(D==0), error('pole'); end
    iD=INV(D+1);
    ph=bitxor(xs,iD);
    for a=1:q-1
      d=bitxor(ph(bitxor(xs,a)+1),ph);
      cnt=accumarray(d(:)+1,1,[q 1]);
      hist=hist+accumarray(cnt+1,1,[q+1 1]).';
      if numel(unique(d))==1
        nConst=nConst+1;
        if q>=8 && (a~=1 || d(1)~=1), constOK=false; end
      end
    end
  end
  pred=zeros(1,q+1);
  if q>=8
    pred(q+1)=nAdm;
    pred(5)=nAdm*(q-2)*(q/4);
    expConst=nAdm;
  else
    pred(q+1)=nAdm*(q-1);
    expConst=nAdm*(q-1);
  end
  pred(1)=nAdm*q*(q-1)-sum(pred(2:end));
  ddtOK=isequal(hist,pred);
  fprintf('E) DDT census = theory : %d   const dirs=%d all=(1,1): %d\n', ...
          ddtOK,nConst,constOK);

  % C) Nonlinearity
  s0=adm(1);
  D=bitxor(bitxor(xs2,xs),s0);
  ph=bitxor(xs,INV(D+1));
  SIGN=1-2*TR(M(:,ph+1)+1);
  W=CHI*SIGN.';
  Wc=W(:,2:q);
  NLdir=(q-max(abs(Wc(:))))/2;
  NLform=q/2-(Kmax-Kmin)/2;
  NLmatch=(NLdir==NLform);
  fprintf('C) NL: direct=%d  formula=%d  match=%d\n',NLdir,NLform,NLmatch);

  % D) Walsh spectrum formula
  specOK=true;
  for beta=1:q-1
    for alpha=0:q-1
      g=bitxor(alpha,beta);
      if TR(g+1)==1
        if W(alpha+1,beta+1)~=0, specOK=false; end
      else
        kap=-1;
        for w=0:q-1
          if bitxor(SQ(w+1),w)==SQ(g+1), kap=w; break; end
        end
        if kap<0, specOK=false; continue; end
        sg=1-2*TR(mul(kap,s0)+1);
        pv=sg*(K(mul(beta,kap)+1)-K(mul(beta,bitxor(kap,1))+1));
        if W(alpha+1,beta+1)~=pv, specOK=false; end
      end
    end
  end
  fprintf('D) Walsh spectrum formula == direct : %d\n',specOK);

  % F) Mobius counterexample
  SIGNi=1-2*TR(M(:,INV+1)+1);
  Wi=CHI*SIGNi.'; Wic=Wi(:,2:q);
  NLinv=(q-max(abs(Wic(:))))/2;
  fprintf('F) NL(x)=0 ; NL(1/x)=%d\n',NLinv);

  % G) Comparison values
  if mod(n,2)==0
    cov=2^(n-1)-2^(n/2-1);
    fprintf('G) covering bound=%d  NL(inverse)=%d  NL(phi)=%d\n',cov,NLinv,NLdir);
  end

  % H) Algebraic degree
  wt=zeros(1,q); for z=0:q-1, wt(z+1)=sum(bitget(z,1:n)); end
  dg=0;
  for beta=1:q-1
    a=TR(vmul(repmat(beta,1,q),ph)+1);
    h=1;
    while h<q
      for i=1:2*h:q
        for j=i+h:i+2*h-1, a(j)=bitxor(a(j),a(j-h)); end
      end
      h=2*h;
    end
    idx=find(a); if ~isempty(idx), dg=max(dg,max(wt(idx))); end
  end
  fprintf('H) algebraic degree=%d (expect %d)\n',dg,n-1);

  SUM=[SUM; n q nAdm ddtOK specOK NLmatch NLdir dg]; %#ok<SAGROW>
end

% B) Kloosterman for n=9..12
fprintf('\n===== Kloosterman value set, n=9..12 =====\n');
for n=9:12
  q=2^n; qm=q-1; red=pp(n);
  expt=zeros(1,qm); v=1;
  for k=1:qm, expt(k)=v; v=2*v; if v>=q, v=bitxor(v,red); end; end
  logt=zeros(1,q); logt(expt+1)=0:qm-1;
  INV=zeros(1,q); INV(2:q)=expt(mod(-logt(2:q),qm)+1);
  TR=zeros(1,q); y=1:q-1; t=y;
  for i=2:n, y=expt(mod(2*logt(y+1),qm)+1); t=bitxor(t,y); end
  TR(2:q)=t;
  iy=INV(2:q); Liy=logt(iy+1); sy=1-2*TR(2:q);
  K=zeros(1,q); K(1)=-1;
  for lam=1:q-1
    pr=expt(mod(logt(lam+1)+Liy,qm)+1);
    K(lam+1)=sum((1-2*TR(pr+1)).*sy);
  end
  B=2*sqrt(q); vv=-floor(B):floor(B);
  cand=vv(mod(vv,4)==3 & abs(vv)<B);
  LWok=isequal(sort(unique(K)),sort(cand));
  NL=q/2-(max(K)-min(K))/2;
  fprintf('n=%2d q=%5d : LW set=%d  NL=%d\n',n,q,LWok,NL);
  SUM=[SUM; n q NaN NaN NaN NaN NL NaN]; %#ok<SAGROW>
end

fprintf('\n==== SUMMARY [n q nAdm ddtOK specOK NLmatch NL deg] ====\n');
disp(SUM);
save('KPL_RSM_UMBRELLA_VERIFICATION.mat','SUM');
fprintf('Done in %.1f s.\n',toc);
