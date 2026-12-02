function accepted=tits_verify_mode_paths(tube,weights,bounds)
% Enumerate complete mode strings independently at the limiting block.
[N,~,~,H]=size(weights);
patterns=dec2bin(0:2^(H+1)-1,H+1)-'0'+1;
accepted=0;
for i=1:N
    largest=-inf(H+1);
    for k=1:size(patterns,1)
        path=patterns(k,:);
        if ~tube.mode{1}(i,path(1)),continue;end
        cost=zeros(1,H);reachable=true;
        for j=1:H
            state=tube.state{j};
            % For each source mode the switch is monotone in incident temperature.
            theta=[state.thL(i),state.thU(i)];
            if path(j)==1,destination=1+(theta>=125);else,destination=1+(theta>122);end
            if ~any(destination==path(j+1)),reachable=false;break;end
            cost(j)=weights(i,path(j),path(j+1),j);
            assert(isfinite(cost(j)));
        end
        if ~reachable,continue;end
        accepted=accepted+1;
        for first=1:H
            sums=cumsum(cost(first:end));
            largest(first,first+1:end)=max(largest(first,first+1:end),sums);
        end
    end
    valid=triu(true(H+1),1);computed=squeeze(bounds(i,:,:));
    assert(all(isfinite(largest(valid))) && max(abs(computed(valid)-largest(valid)))<1e-9);
end
end
