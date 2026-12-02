function [traces,matches]=replay_equal_storage_histories(records,out)
% Reconstruct the two reported D16 packets from their saved common seed.
pairs=readtable(fullfile(records,'crossroad_history_pairs.csv'),'TextType','string');
verification=readtable(fullfile(records,'crossroad_separation_verification.csv'),'TextType','string');
roads=readtable(fullfile(records,'crossroad_history_summary.csv'),'TextType','string');
plans=load(fullfile(records,'crossroad_history_plans.mat'),'allPlans');
cases=readtable(fullfile(fileparts(mfilename('fullpath')),'inputs','simulation_cases.csv'),'TextType','string');
m=tits_setup(4,table2struct(cases(cases.Case=="D16",:)));
indices=find(pairs.Road=="D16" & pairs.EqualBVQ & pairs.Verified & pairs.WidthFull>1e-8);
assert(numel(indices)==2 && numel(indices)==roads.EqualBVQPositive(roads.Road=="D16"));
traces=table;matches=table;
for entry=indices'
    row=pairs(entry,:);r=plans.allPlans{entry};s=r.seedState;i=r.follower;opening=r.opening;C=2;
    v=verification(verification.Road==row.Road & verification.Seed==row.Seed & ...
        verification.EndShift==row.EndShift & verification.PairRule==row.PairRule,:);
    assert(height(v)==1 && abs(v.PastOpening-opening)<1e-11);
    packet={r.packetA,r.packetB};sides=cell(1,2);
    for side=1:2
        rec=tits_history_past(m,s.S,s.pr,s.c,s.t,s.lead,packet{side},opening,C,i);sides{side}=rec;
        [step,vehicle]=ndgrid(0:numel(packet{side}),1:numel(s.c));
        part=table(repmat(row.EndShift,numel(step),1),side+zeros(numel(step),1),vehicle(:),step(:), ...
            s.t+step(:)*m.p.T,rec.u(:),rec.exact(:),rec.storage(:),rec.exact(:)+rec.storage(:),rec.lo(:),rec.hi(:), ...
            'VariableNames',strsplit('EndShift Side Follower Step Time_s IssuedKnot Balance Storage JointResource ObservedLower ObservedUpper'));
        traces=[traces;part]; %#ok<AGROW>
    end
    A=sides{1};B=sides{2};f=r.future;N=numel(s.c);
    assert(max(abs(A.D-r.DA),[],'all')<1e-11 && max(abs(B.D-r.DB),[],'all')<1e-11);
    [ok,obs]=tits_check_history_opening(A,B,f,opening,C,f.Lc);
    assert(ok && ~obs.online && v.OnlineWidth==0 && ~v.NativeDecision);
    mid=(A.S.x(i,:)+B.S.x(i,:))/2;delta=(A.S.x(i,:)-B.S.x(i,:))/2;
    free=4:2+numel(r.packetA);g=mid*m.cert.P(:,:,A.c(i));normal=g(free);
    correction=abs(normal*delta(free)')/norm(normal);
    mismatch=max(abs([A.S.x(:,1:3)-B.S.x(:,1:3),A.S.v-B.S.v,A.S.th-B.S.th,A.S.P-B.S.P,A.c-B.c]),[],2);
    qdiff=max(abs(A.S.x(:,4:end)-B.S.x(:,4:end)),[],2);
    part=table(row.EndShift+zeros(N,1),(1:N)',opening+zeros(N,1),mismatch,qdiff,A.exact(end,:)',B.exact(end,:)', ...
        A.storage(end,:)',B.storage(end,:)',(A.exact(end,:)+A.storage(end,:))',(B.exact(end,:)+B.storage(end,:))', ...
        f.U',f.Lc',A.lo(end,:)',A.hi(end,:)',B.lo(end,:)',B.hi(end,:)',correction*(double((1:N)'==i)), ...
        'VariableNames',strsplit('EndShift Follower Opening MeasuredAndLatestDifference QueueDifference BalanceA BalanceB StorageA StorageB ResourceA ResourceB UpperA LowerB ObservedLowerA ObservedUpperA ObservedLowerB ObservedUpperB ProjectionCorrectionNorm'));
    assert(max(mismatch)==0 && max(abs(part.BalanceA-part.BalanceB))<3e-16 && ...
        max(abs(part.StorageA-part.StorageB))<3e-16 && max(abs(part.ResourceA-part.ResourceB))<1e-15);
    assert(abs(part.BalanceA(i)-v.CarriedA)<2e-13 && abs(qdiff(i)-v.QueueDifference)<1e-12);
    matches=[matches;part]; %#ok<AGROW>
end
writetable(traces,fullfile(out,'equal_storage_history_traces.csv'));
writetable(matches,fullfile(out,'equal_storage_history_matches.csv'));
end
