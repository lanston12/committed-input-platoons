function [fleet,individual]=tits_complete_frontier(B,K,D,G,guard)
% Rows [capacity, opening] generate upper orthants. No discretization in C.
[N,J]=size(B);individual=cell(N,1);
for i=1:N
    v=[0 0];
    for j=J:-1:1
        if ~guard(i,j),v=zeros(0,2);break;end
        lower=v(:,2);delta=D(i,:,j);cap=G(i,:,j);
        opening=max(B(i,j),lower+delta);
        c=max(max(v(:,1),K(i,j)),max(lower+cap,opening));
        z=sortrows([c(:),opening(:)],[1 2]);
        keep=[true;z(2:end,2)<cummin(z(1:end-1,2))];
        v=z(keep,:);
    end
    individual{i}=v;
end
fleet=zeros(0,2);
if any(cellfun(@isempty,individual)),return;end
values=vertcat(individual{:});caps=unique(values(:,1));
for cap=caps'
    need=0;
    for i=1:N
        z=individual{i};j=find(z(:,1)<=cap,1,'last');
        if isempty(j),need=inf;break;end
        need=max(need,z(j,2));
    end
    if isfinite(need) && (isempty(fleet) || need<fleet(end,2)),fleet(end+1,:)=[cap,need];end %#ok<AGROW>
end
end
