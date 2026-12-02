function result = reproduce_interval_unit_checks(outputDirectory)
% Isolated replay of the archived scalar interval test on its original coefficients.
% Writes only its own CSV into a caller-selected directory.
if nargin == 0
    outputDirectory = tempname;
end
if ~isfolder(outputDirectory)
    mkdir(outputDirectory);
end
here = fileparts(mfilename('fullpath'));
frozen = load(fullfile(here, 'geometry_frozen.mat'), 'p', 'cat');
cache = compileEdges(frozen.p, frozen.cat);
rng(20261127, 'twister');
result = struct2table(checkIntervals(frozen.p, frozen.cat, cache, 2000));
writetable(result, fullfile(outputDirectory, 'interval_unit_checks.csv'));
end

function [A,J]=model(p,d,g)
% Exact sampled physical error dynamics of manuscript Eq.(6), h constant.
% z=[e;r;q_k;q_(k-1);...;q_(k-D)], u=q_(k+1).
% w=[pred_a0;pred_a1;own_residual0;own_residual1] (FOH endpoints).
n=p.n; T=p.Ts; h=p.h; A=zeros(n); A(1:2,1:2)=[1 T;0 1];
A(1:2,3+d)=A(1:2,3+d)+g*p.G(1:2,3); A(1:2,2+d)=A(1:2,2+d)+g*p.G(1:2,4);
for j=4:n, A(j,j-1)=1; end
p0=zeros(1,n+4); p0(n+1)=1; p1=zeros(1,n+4); p1(n+2)=1;
a0=zeros(1,n+4); a0(3+d)=g; a0(n+3)=1; a1=zeros(1,n+4); a1(2+d)=g; a1(n+4)=1;
% e(theta) is cubic; J integrates e^2 exactly over theta in [0,1].
C=zeros(4,n+4); C(1,1)=1; C(2,2)=T; C(2,:)=C(2,:)-h*T*a0;
C(3,:)=T^2/2*(p0-a0)-h*T/2*(a1-a0); C(4,:)=T^2/6*((p1-p0)-(a1-a0));
J=sym(C'*p.H*C);
end
function A=sym(A), A=(A+A')/2; end
function cache=compileEdges(p,cat)
% Schur elimination of all external FOH endpoints. R(z,u)=max_w residual.
% For each gain endpoint, store a>0, b row, C matrix, so R=a*u^2+b*z*u+z'*(C-Psource)*z.
n=p.n; cache=cell(2,1);
for c=1:2
    a=cat.cells(c); P=a.P; vv=a.g_domain(:).'; tmp=struct([]);
    for j=1:numel(vv)
        [A,J]=model(p,a.delay_samples,vv(j)); Dw=sym(cat.gamma*p.W-p.G'*P*p.G-J(n+1:end,n+1:end));
        assert(min(eig(Dw))>0,'Disturbance elimination is not valid.'); S=p.G'*P*p.B; L=p.G'*P*A+J(n+1:end,1:n);
        tmp(j).a=p.B'*P*p.B+S'*(Dw\S); tmp(j).b=2*(p.B'*P*A+S'*(Dw\L));
        tmp(j).C=sym(A'*P*A+J(1:n,1:n)+L'*(Dw\L)); assert(tmp(j).a>0);
    end
    cache{c}=tmp;
end
end
function cs=polys(z,source,dest,cat,cache)
cs=zeros(numel(cache{dest}),3); P=cat.cells(source).P;
for j=1:size(cs,1), a=cache{dest}(j); cs(j,:)=[a.a,a.b*z,z'*(a.C-P)*z]; end
end
function f=val(cs,u), f=max(cs*[u^2;u;1]); end
function [jmin,umin]=minDebit(cs,lo,hi)
% Exact convex envelope minimization in one dimension: endpoints, individual
% stationary points, and intersections of active quadratics suffice.
cand=[lo hi];
for i=1:size(cs,1)
    cand(end+1)=max(lo,min(hi,-cs(i,2)/(2*cs(i,1)))); %#ok<AGROW>
    for j=1:i-1
        d=cs(i,:)-cs(j,:);
        if abs(d(1))<1e-12
            if abs(d(2))>1e-14, u=-d(3)/d(2); if u>=lo && u<=hi, cand(end+1)=u; end; end %#ok<AGROW>
        else
            det=d(2)^2-4*d(1)*d(3);
            if det>=0
                for u=(-d(2)+[-1 1]*sqrt(det))/(2*d(1)), if u>=lo && u<=hi, cand(end+1)=u; end; end %#ok<AGROW>
            end
        end
    end
end
v=arrayfun(@(u)val(cs,u),cand); [x,i]=min(v); umin=cand(i); jmin=max(0,x);
end
function [ok,lo,hi]=interval(cs,lo,hi,cap)
ok=true;
for j=1:size(cs,1)
    a=cs(j,1); b=cs(j,2); c=cs(j,3)-cap; det=b*b-4*a*c;
    if det< -1e-12, ok=false; return; end
    mid=-b/(2*a); half=sqrt(max(0,det))/(2*a); lo=max(lo,mid-half); hi=min(hi,mid+half);
    if lo>hi+1e-10, ok=false; return; end
end
hi=max(hi,lo);
end
function u=clip(u,l,h), u=max(l,min(h,u)); end
function tests=checkIntervals(p,cat,cache,N)
accepted=0; empty=0; endpointFail=0; falseExcluded=0; minFail=0;
for i=1:N
    x=.2*randn(p.n,1); x(3)=clip(x(3),-p.qmax,p.qmax); s=randi(2); d=randi(2); cs=polys(x,s,d,cat,cache);
    lo=max(-p.qmax,x(3)-.03); hi=min(p.qmax,x(3)+.03); [j,u]=minDebit(cs,lo,hi);
    cap=(.2+1.1*rand)*j; [ok,a,b]=interval(cs,lo,hi,cap);
    if ok, accepted=accepted+1; endpointFail=endpointFail+(max(val(cs,a),val(cs,b))>cap+1e-8); else, empty=empty+1; end
    gr=linspace(lo,hi,201); rr=arrayfun(@(q)val(cs,q),gr); if ok, out=gr<a-1e-9|gr>b+1e-9; else, out=true(size(gr)); end
    falseExcluded=falseExcluded+sum(out & rr<cap-1e-8); minFail=minFail+(max(0,val(cs,u))>max(0,min(rr))+1e-8);
end
tests=struct('Trials',N,'Nonempty',accepted,'Empty',empty,'EndpointFailures',endpointFail,'FalseExclusionsOnGrid',falseExcluded,'MinimumDebitFailures',minFail);
assert(endpointFail==0 && falseExcluded==0 && minFail==0,'Interval unit test failed.');
end
