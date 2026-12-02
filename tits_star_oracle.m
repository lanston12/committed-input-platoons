function value=tits_star_oracle(g,q,um,du)
% Linear minimum on the tree with one shared first action and free suffixes.
[H,M]=size(g);
grid=unique(round(min(um,max(-um,[q+du*(-H:H), ...
    -um+du*(-2*H:2*H),um+du*(-2*H:2*H)])),14));
adj=abs(grid(:)-grid)<=du+1e-10;
sumCost=zeros(size(grid));
for b=1:M
    cost=g(H,b)*grid;
    for j=H-1:-1:1
        edges=repmat(cost,numel(grid),1);
        edges(~adj)=inf;
        cost=g(j,b)*grid+min(edges,[],2)';
    end
    sumCost=sumCost+cost;
end
value=min(sumCost(abs(grid-q)<=du+1e-10));
end
