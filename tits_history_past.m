function R=tits_history_past(m,S,pr,c,t,lead,cmd,b0,C,vehicle)
if nargin<10,vehicle=1;end
H=numel(cmd);N=numel(c);T=m.p.T;
f=zeros(H+1,N); R=struct('D',f,'storage',f,'exact',f,'lo',f,'hi',f,'flow',f,'spill',f,'qerr',f,'gap',f,'guards',true(size(f)),'u',f,'legal',0);
R.storage(1,:)=m.stor(m.cert,S.x,c)';R.exact(1,:)=b0;R.lo(1,:)=b0;R.hi(1,:)=b0;R.u(1,:)=S.x(:,3)';
R.gap(1,:)=8+m.p.h*S.v'+S.x(:,1)';R.guards(1,:)=R.gap(1,:)>=8 & S.v'>=0 & S.v'<=m.p.vlimit & S.th'>=32 & S.th'<=300;
R.obsUpper=f;R.obsLower=f;u=S.x(:,3);
for j=1:H
    u(vehicle)=cmd(j); R.legal=max([R.legal;abs(u-S.x(:,3))-m.p.T*m.p.rate;abs(u)-m.p.qmax]);
    [S,c,F]=tits_step(m,S,c,pr,t+(j-1)*T,u,[lead(1) lead(1)]);
    r=j+1;R.D(r,:)=R.D(j,:)+F.debit';R.flow(r,:)=F.flow';R.guards(r,:)=F.ok';R.gap(r,:)=F.gap';
    R.exact(r,:)=min(C,R.exact(j,:)-F.debit');R.lo(r,:)=min(C,R.lo(j,:)-F.observed');
    R.hi(r,:)=min(C,R.hi(j,:)-F.observedLower');R.storage(r,:)=m.stor(m.cert,S.x,c)';
    R.obsUpper(r,:)=F.observed';R.obsLower(r,:)=F.observedLower';R.u(r,:)=u';R.spill(r,:)=max(0,R.exact(j,:)-F.debit'-C);
    R.qerr(r,:)=R.exact(r,:)+R.storage(r,:)-min(C+R.storage(r,:),R.exact(j,:)+R.storage(j,:)-F.flow');
end
assert(R.legal<1e-9 && all(R.lo<=R.exact+1e-8 & R.exact<=R.hi+1e-8,'all'));
R.S=S;R.c=c;
end
