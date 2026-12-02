function [Q,settings] = tits_branches(m,S,pr,t,lead,old)
% Explicit admissible joint continuations. All begin with the same observed lead.
p=m.p; N=size(S.x,1); H=p.Hor;
L=1.8*(.60*2*pi/13+.32*2*pi/4.3);
settings=[-.015 0 1;0 0 1;.015 0 1;-.015 -L 1;-.015 L 1; ...
    .015 -L 1;.015 L 1;-.015 -L .75;-.015 L 1.25;.015 -L .75;.015 L 1.25];
M=size(settings,1);
Q.A=zeros(H,H,H,N,M); Q.g=zeros(H,H,N,M); Q.j=zeros(H,N,M);
for b=1:M
    X=zeros(N,12,H+1); X(:,:,1)=S.x;
    mode=zeros(N,H); flow=mode; state=S; c=old; branch=pr;
    branch.bias(:)=settings(b,1); branch.tc(:)=settings(b,3);
    delta=p.T*settings(b,2);
    for j=1:H
        [state,c,F]=tits_step(m,state,c,branch,t+(j-1)*p.T,S.x(:,3), ...
            lead(1)+delta*[j-1 j]);
        X(:,:,j+1)=state.x;
        mode(:,j)=c;
        flow(:,j)=F.flow;
        % Gain can vary by segment. All tested actions have the same physical
        % ports and taps, so this choice defines one admissible joint branch.
        if b>3,flow(:,j)=flow(:,j)+F.observed-F.debit;end
    end
    for i=1:N
        [Q.A(:,:,:,i,b),Q.g(:,:,i,b),Q.j(:,i,b)]=m.prefix(m.cert, ...
            reshape(X(i,:,:),12,H+1)',mode(i,:)',flow(i,:)',old(i),H);
    end
end
end
