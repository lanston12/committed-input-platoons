function B=tits_branch_bound(m,Q,i,q,C,legacy)
% Fixed-branch supports, a shared-first-action relaxation and capacity cuts.
% LP objectives supply candidates only. Lower bounds come from supports.
p=m.p; H=p.Hor; M=size(Q.j,3); n=H*M; du=p.T*p.rate; um=p.qmax;
A=reshape(Q.A(:,:,:,i,:),H,H,H,M);
g=reshape(Q.g(:,:,i,:),H,H,M);
j0=reshape(Q.j(:,i,:),H,M);
if nargin<6,legacy=true;end
B.old=0; B.extra=0; B.na=0; B.cap=0; B.cAware=0;
for b=1:M
    if legacy && b<=3
        [~,v]=m.legacyBracket(A(:,:,:,b),g(:,:,b),j0(:,b),q,um,du);
        B.old=max(B.old,v);
    end
end
d=eye(H)-diag(ones(H-1,1),-1);
u1=zeros(H,1); u1(1)=q;
D=kron(eye(M),d); rhs=repmat(u1,M,1);
G=[D;-D]; h=du+[rhs;-rhs];
eq=zeros(M-1,n);
for b=2:M,eq(b-1,[1,1+(b-1)*H])=[1,-1];end
lo=max(-um,q-du*(1:H)');
hi=min(um,q+du*(1:H)');
lb=repmat(lo,M,1); ub=repmat(hi,M,1);
opt=optimoptions('linprog','Display','none','Algorithm','dual-simplex', ...
    'OptimalityTolerance',1e-9,'ConstraintTolerance',1e-9);
x0=q*ones(H,M);
Fp=zeros(0,n); cp=zeros(0,1); Fc=Fp; cc=cp;
rowsPer=H+1;
for iter=1:2
    [P,cP,I,cI]=cuts(A,g,j0,x0,lo,hi,rowsPer);
    Fp=[Fp;P]; cp=[cp;cP]; Fc=[Fc;I]; cc=[cc;cI]; %#ok<AGROW>
    if iter==1 || isempty(primal)
        oldRows=(1:size(P,1))';
    else
        oldRows=[oldRows;size(Fp,1)-size(P,1)+(1:size(P,1))']; %#ok<AGROW>
    end
    [primal,~,flag,~,mult]=linprog([zeros(n,1);1], ...
        [G zeros(size(G,1),1);Fp -ones(size(Fp,1),1)], [h;-cp], ...
        [eq zeros(M-1,1)],zeros(M-1,1),[lb;0],[ub;inf],opt);
    if flag<=0,break;end
    w=max(0,mult.ineqlin(size(G,1)+1:end));
    if sum(w)>0
        w=w/sum(w);
        B.na=max(B.na,support(w'*Fp,w'*cp,H,M,q,um,du));
    end
    x0=reshape(primal(1:n),H,M);
end
% Pure capacity lower: each DC minorant is independently necessary.
boxLo=[sum(min(Fc.*lb',Fc.*ub'),2)+cc];
[~,idx]=maxk(boxLo,min(4,numel(boxLo)));
for r=idx(:)'
    B.cap=max(B.cap,support(Fc(r,:),cc(r),H,M,q,um,du));
end
% A single-branch support over the expanded sample set has private recourse.
for r=oldRows(:)'
    z=floor(mod(r-1,rowsPer*M)/rowsPer)+1;
    cols=(z-1)*H+(1:H);
    B.extra=max(B.extra,support(Fp(r,cols),cp(r),H,1,q,um,du));
end
B.extra=max(B.extra,B.old);
B.na=max(B.na,B.extra);
B.cAware=B.na;
if B.cap>C
    B.cAware=inf;
elseif isfinite(C) && any(sum(max(Fc.*lb',Fc.*ub'),2)+cc>=C-1e-8)
    [~,~,flag,~,mult]=linprog([zeros(n,1);1], ...
        [G zeros(size(G,1),1);Fp -ones(size(Fp,1),1);Fc zeros(size(Fc,1),1)], ...
        [h;-cp;C-cc],[eq zeros(M-1,1)],zeros(M-1,1),[lb;0],[ub;inf],opt);
    if flag>0
        w=max(0,mult.ineqlin(size(G,1)+(1:size(Fp,1))));
        mu=max(0,mult.ineqlin(size(G,1)+size(Fp,1)+(1:size(Fc,1))));
        if sum(w)>0
            s=sum(w); w=w/s; mu=mu/s;
            B.cAware=max(B.na,support(w'*Fp+mu'*Fc,w'*cp+mu'*(cc-C),H,M,q,um,du));
        end
    end
end
end

function [P,cP,F,cI]=cuts(A,g,j0,x,lo,hi,rowsPer)
[H,M]=size(x);
J=H*(H+1)/2;
P=zeros(M*rowsPer,H*M); cP=zeros(M*rowsPer,1);
F=zeros(M*J,H*M); cI=zeros(M*J,1);
for b=1:M
    u=x(:,b);
    vals=zeros(H+1,1); grad=zeros(H,H+1);
    for l=1:H
        Q=A(:,:,l,b);
        grad(:,l+1)=2*Q*u+g(:,l,b);
        vals(l+1)=u'*Q*u+g(:,l,b)'*u+j0(l,b);
    end
    cols=(b-1)*H+(1:H);
    ix=(b-1)*rowsPer+(1:rowsPer);
    P(ix,cols)=grad';
    cP(ix)=vals-grad'*u;
    rho=max(abs(lo-u),abs(hi-u));
    k=(b-1)*J;
    for r=0:H-1
        if r==0,quad=0;else,quad=rho'*abs(A(:,:,r,b))*rho;end
        for l=r+1:H
            k=k+1;
            a=(grad(:,l+1)-grad(:,r+1))';
            F(k,cols)=a;
            cI(k)=vals(l+1)-vals(r+1)-a*u-quad;
        end
    end
end
end

function v=support(g,c,H,M,q,um,du)
v=c+tits_star_oracle(reshape(g,H,M),q,um,du);
v=v-1e-8*(1+abs(v)+abs(c)+um*sum(abs(g)));
end
