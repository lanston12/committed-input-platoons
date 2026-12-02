function bounds=tits_mode_path_bounds(reachable,weights,tight)
% Max-plus recursion on reachable hysteresis modes for every contiguous interval.
[N,~,~,H]=size(weights);
bounds=zeros(N,H+1,H+1);
for first=1:H
    value=zeros(N,2);
    value(~reachable{first})=-inf;
    for step=first:H
        edges=weights(:,:,:,step);
        cold=max(value(:,1)+edges(:,1,1),value(:,2)+edges(:,2,1));
        hot =max(value(:,1)+edges(:,1,2),value(:,2)+edges(:,2,2));
        value=[cold,hot];
        top=max(value,[],2);
        assert(all(isfinite(top) & top<=tight(:,first,step+1)+1e-9));
        % tight is itself a valid upper. The min absorbs arithmetic summation drift.
        bounds(:,first,step+1)=min(top,tight(:,first,step+1));
    end
end
end
