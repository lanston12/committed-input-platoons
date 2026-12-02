function u=tits_inverse(m,S,c,pr,t,a,eta,previewEnd,offset)
% The inverse of the settled active force is only a command preference.
p=m.p;
q=S.x(:,3);
f=m.fade(S.th);
n=sum(m.K(c,:).*S.x,2);
lead=.115+p.delayOffset+.065*(1-f)/.35+.16;
G=m.grade(min(t+lead,previewEnd),pr);
phi=atan(G);
pass=-9.81*(sin(phi)+.006*cos(phi))-3.98125*S.v.*abs(S.v)./pr.mass;
e=S.x(:,1)+lead.*(S.x(:,2)-p.h*a(:,2));
r=S.x(:,2)+lead.*(a(:,1)-a(:,2));
request=(r+e/p.h)/p.h-pass;
desired=min(p.qmax,max(-p.qmax,max(0,request)/.97+min(0,request)./f));
if nargin<9,offset=0;end
virtual=n+min(eta,max(-eta,desired-n))+offset;
du=p.rate*p.T;
u=min(min(p.qmax,q+du),max(max(-p.qmax,q-du),virtual));
end
