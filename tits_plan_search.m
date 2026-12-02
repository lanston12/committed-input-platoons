function R=tits_plan_search(m,tube,C,ids,refine)
% Retain the four shape grids and poll every coordinate of a legal plan.
p=m.p; H=p.Hor; du=p.rate*p.T;
if nargin<4,ids=1:numel(tube.guard);end
if nargin<5,refine=true;end
q=tube.state{1}.x(ids,3); N=numel(ids);
if H==5
    shapes=[1 1 1 1 1;1 2 3 4 5;1 2 2 2 2;1 1 0 0 0];
else
    j=1:H; shapes=[ones(1,H);j;min(2,j);double(j<=2)];
end
U=zeros(N,H,4*81);
for j=1:size(shapes,1)
    a=shapes(j,:); [lo,hi]=m.shapeLimits(q,p,a);
    d=lo+(hi-lo)*linspace(0,1,81);
    U(:,:,(j-1)*81+(1:81))=q+a.*reshape(d,N,1,[]);
end
R.legacyCount=size(U,3);
base=tits_receipt(m,tube,U,ids);
R.book=min(mask(base.Bbook,base.guard & base.Cbook<=C & base.Bbook<=C),[],2);
R.shape=min(mask(base.B,base.guard & base.C<=C & base.B<=C),[],2);
B=base.B; cap=base.C; guard=base.guard;
if refine
    % Two starts retain both reserve-oriented and capacity-oriented directions.
    for w=[0 .5]
        [~,ix]=min(score(B,cap,guard,C,w),[],2);
        x=pick(U,ix);
        for step=[du/2,du/4,du/8]
            cand=repmat(x,1,1,2*H+1);
            for j=1:H
                cand(:,j,2*j)=x(:,j)+step;
                cand(:,j,2*j+1)=x(:,j)-step;
            end
            prev=repmat(q,1,1,size(cand,3));
            for j=1:H
                cand(:,j,:)=min(min(p.qmax,prev+du),max(max(-p.qmax,prev-du),cand(:,j,:)));
                prev=cand(:,j,:);
            end
            r=tits_receipt(m,tube,cand,ids);
            [~,ix]=min(score(r.B,r.C,r.guard,C,w),[],2);
            x=pick(cand,ix);
            U=cat(3,U,cand); B=[B r.B]; cap=[cap r.C]; guard=[guard r.guard]; %#ok<AGROW>
        end
    end
end
[R.upper,ix]=min(mask(B,guard & cap<=C & B<=C),[],2);
R.plan=pick(U,ix);
R.planCap=cap(sub2ind(size(cap),(1:N)',ix));
R.planCap(~isfinite(R.upper))=inf;
R.B=B; R.C=cap; R.guard=guard;
R.candidates=U;
end

function x=score(B,C,ok,capacity,w)
x=mask(B+w*C+20*max(0,max(B,C)-capacity),ok);
end

function v=mask(v,ok)
v(~ok)=inf;
end

function X=pick(U,ix)
[N,H,~]=size(U);
X=zeros(N,H);
for i=1:N,X(i,:)=U(i,:,ix(i));end
end
