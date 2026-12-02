function [valid,w]=tits_check_history_opening(A,B,f,x,C,L)
% Replay each debit, including observed bounds, independently of the preimage formula.
N=size(A.D,2);exact=zeros(2,N);lower=exact;upper=exact;past=true;
for h=1:2
    if h==1,r=A;else,r=B;end
    b=x+zeros(1,N);lo=b;hi=b;
    for j=2:size(r.D,1)
        b=min(C,b-(r.D(j,:)-r.D(j-1,:)));
        lo=min(C,lo-r.obsUpper(j,:));hi=min(C,hi-r.obsLower(j,:));
        assert(all(lo<=b+2e-8 & b<=hi+2e-8));
        past=past && all(b>=-2e-12);
    end
    past=past && all(r.guards,'all') && r.legal<1e-9;
    exact(h,:)=b;lower(h,:)=lo;upper(h,:)=hi;
end
Apass=all(f.guards & exact(1,:)+2e-12>=f.U & C>=f.K);
Bfail=exact(2,:)<L-2e-12 | C<f.k;
valid=x>=0 && x<=C && past && Apass && any(Bfail);
w=struct('past',past,'A',exact(1,:),'B',exact(2,:),'Alo',lower(1,:),'Bhi',upper(2,:), ...
    'jointA',Apass,'excluded',Bfail,'online',all(f.guards & lower(1,:)>=f.U & C>=f.K) && any(upper(2,:)<L | C<f.k), ...
    'Qdiff',exact(1,:)+A.storage(end,:)-exact(2,:)-B.storage(end,:));
end
