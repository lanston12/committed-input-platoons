function z=tits_fleet_region(DA,DB,U,K,L,k,C,xmax,guards)
% Exact set obtained with these fixed compatible plans and necessary tests.
% Each column is one account. Rows include the zero-debit historical origin.
U=U(:)';K=K(:)';L=L(:)';k=k(:)';
ga=DA-cummin(DA,1);gb=DB-cummin(DB,1);
z.pastFloor=max(max(DA,[],1),max(DB,[],1));
z.pastCap=max(max(ga,[],1),max(gb,[],1));
z.aFloor=DA(end,:)+U;z.aCap=max(K,ga(end,:)+U);
z.bCeiling=DB(end,:)+L;z.unconditional=k>C | C-gb(end,:)<L;
z.low=max([0 z.pastFloor z.aFloor]);z.high=min(C,xmax);z.closed=true;
if ~any(z.unconditional)
    threshold=max(z.bCeiling);
    if threshold<=z.high,z.high=threshold;z.closed=false;end
end
z.guard=all(guards(:));z.capOK=all([z.pastCap z.aCap]<=C);
z.nonempty=z.guard && z.capOK && (z.low<z.high || (z.closed && z.low==z.high));
z.width=0;if z.nonempty,z.width=z.high-z.low;end
z.positive=z.nonempty && z.width>1e-8;
end
