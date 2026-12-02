function f=tits_history_future(m,A,B,pr,t,lead,C)
% One common joint plan on A. Each B cut is supported on admissible joint branches.
N=size(A.S.x,1);tube=tits_tube(m,A.S,pr,t,lead,A.c);
plan=tits_plan_search(m,tube,C,1:N,true);r=tits_receipt(m,tube,plan.plan);
[Q,~]=tits_branches(m,B.S,pr,t,lead,B.c);
f=struct('plan',plan.plan,'U',r.B','K',r.C','guards',r.guard','L',zeros(1,N),'Lc',zeros(1,N),'k',zeros(1,N));
for i=1:N
    x=tits_branch_bound(m,Q,i,B.S.x(i,3),C);
    f.L(i)=x.na;f.Lc(i)=x.cAware;f.k(i)=x.cap;
end
end
