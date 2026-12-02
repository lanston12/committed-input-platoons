function out = run_minimal(mode,out)
% RUN_MINIMAL  Replay the main numerical examples in the T-ITS manuscript.
% run_minimal                 Core examples and published frontier comparison
% run_minimal('smoke')        Also simulate three seconds on D07 and D10
% run_minimal('full')         Also recompute all sixteen 120-second frontiers
% run_minimal(mode,folder)    Write all generated CSVs to the specified folder
if nargin<1, mode='core'; end
mode=validatestring(mode,{'core','smoke','full'});
if nargin<2, out=tempname; end
if ~isfolder(out), mkdir(out); end
here=fileparts(mfilename('fullpath'));
records=fullfile(here,'records');

unit=reproduce_interval_unit_checks(out);
assert(isequal(unit{1,:},[2000 1352 648 0 0 0]));
[~,matches]=replay_equal_storage_histories(records,out);
assert(height(matches)==8);
checkD16(records,out);
checkPath315(records,out);
checkFleet(records,out);
ref=readtable(fullfile(records,'continuous_certificate_frontiers.csv'),'TextType','string');
comparison=readtable(fullfile(records,'tight_stagewise_comparison.csv'),'TextType','string');
compareRoads(ref,comparison,out);

if ~strcmp(mode,'core')
    generated=fullfile(out,'simulated_frontiers');
    if ~isfolder(generated), mkdir(generated); end
    [frontiers,thresholds]=run_frozen_resource_frontiers(generated,strcmp(mode,'smoke'));
    if strcmp(mode,'full')
        compareTables(sortrows(frontiers,{'Case','Method','Follower','CapacityFrom'}), ...
            sortrows(ref,{'Case','Method','Follower','CapacityFrom'}), ...
            {'Case','Method','Follower'},{'CapacityFrom','NextCapacity','MinOpening'});
        compareTables(sortrows(thresholds,{'Case','Method'}),sortrows(comparison,{'Case','Method'}), ...
            {'Case','Method'},{'MinCapacity','MinOpeningAtMinCap','MinOpeningAt2','RealizedMaxDraw','RMS_m','Breakpoints'});
    end
end
fprintf('All %s checks passed. Output folder: %s\n',mode,out);
end

function checkD16(records,out)
pairs=readtable(fullfile(records,'crossroad_history_pairs.csv'),'TextType','string');
archive=load(fullfile(records,'crossroad_history_plans.mat'),'allPlans');
cases=readtable(fullfile(fileparts(mfilename('fullpath')),'inputs','simulation_cases.csv'),'TextType','string');
m=tits_setup(4,table2struct(cases(cases.Case=="D16",:)));
summary=table;
for n=1:height(pairs)
    p=archive.allPlans{n}; s=p.seedState; i=p.follower; C=2;
    A=tits_history_past(m,s.S,s.pr,s.c,s.t,s.lead,p.packetA,p.opening,C,i);
    B=tits_history_past(m,s.S,s.pr,s.c,s.t,s.lead,p.packetB,p.opening,C,i);
    f=tits_history_future(m,A,B,s.pr,pairs.Match_s(n),s.lead,C);
    assert(max(abs([f.U-p.future.U,f.Lc-p.future.Lc]))<4e-7);
    guard=[all(A.guards,'all'),all(B.guards,'all'),f.guards];
    region=tits_fleet_region(A.D,B.D,f.U,f.K,f.Lc,f.k,C,C,guard);
    assert(region.positive && ~region.closed && max(abs([region.low-pairs.Low(n),region.high-pairs.High(n)]))<4e-7);
    [pass,w]=tits_check_history_opening(A,B,f,p.opening,C,f.Lc);
    assert(pass && ~w.online && f.U(i)<w.A(i) && w.B(i)<f.Lc(i));
    row=table(pairs.EndShift(n),region.low,region.high,region.width,f.U(i),w.A(i),w.B(i),f.Lc(i),w.online, ...
        'VariableNames',{'EndShift','Low','High','Width','UpperA','ReserveA','ReserveB','LowerB','OnlineBoth'});
    summary=[summary;row]; %#ok<AGROW>
end
writetable(summary,fullfile(out,'d16_recomputed_certificates.csv'));
disp(summary);
end

function checkPath315(records,out)
p=load(fullfile(records,'path315.mat'));
m=tits_setup(4); C=2;
A=tits_history_past(m,p.S,p.pr,p.c,p.t,p.lead,p.u{1},p.opening,C);
B=tits_history_past(m,p.S,p.pr,p.c,p.t,p.lead,p.u{2},p.opening,C);
f=tits_history_future(m,A,B,p.pr,p.entry,p.lead,C);
[pass,w]=tits_check_history_opening(A,B,f,p.opening,C,f.Lc);
region=tits_fleet_region(A.D,B.D,f.U,f.K,f.Lc,f.k,C,1,[all(A.guards,'all'),all(B.guards,'all'),f.guards]);
assert(pass && w.online && max(abs(w.Qdiff))<1e-9 && w.A(1)<w.B(1) && ~region.closed);
reported=[0.666082,0.717367,0.478454,0.508353,0.454537,0.535719,0.461370,0.525601];
values=[region.low,region.high,w.A(1),w.B(1),f.U(1),f.Lc(1),w.Alo(1),w.Bhi(1)];
assert(all(abs(values-reported)<6e-7));
writetable(array2table(values,'VariableNames',{'Low','High','ReserveA','ReserveB','UpperA','LowerB','ObservedLowerA','ObservedUpperB'}), ...
    fullfile(out,'path315_recomputed_certificate.csv'));
end

function checkFleet(records,out)
data=load(fullfile(records,'fleet_inputs.mat'),'histories');
n=numel(data.histories); assert(n==702);
tableRows=zeros(2*n,8); count=zeros(1,2); reversals=count;
for j=1:n
    h=data.histories{j}; C=2;
    for limit=[1 2]
        z=tits_fleet_region(h.DA,h.DB,h.U,h.K,h.Lc,h.k,C,limit,h.guards);
        reversed=false; x=min(limit,h.opening);
        if z.positive
            if x<=z.low || x>=z.high, x=(z.low+z.high)/2; end
            a=terminalReserve(h.DA,x,C); b=terminalReserve(h.DB,x,C);
            reversed=all(b>=a-1e-10) && any(b>a+1e-9);
        end
        count(limit)=count(limit)+z.positive;
        reversals(limit)=reversals(limit)+reversed;
        tableRows(2*j-2+limit,:)=[h.id,limit,z.low,z.high,z.closed,z.positive,x,reversed];
    end
end
assert(isequal(count,[29 76]) && reversals(1)==27);
writetable(array2table(tableRows,'VariableNames',{'HistoryID','OpeningLimit','Low','High','UpperClosed','Positive','TestOpening','ReserveReversal'}), ...
    fullfile(out,'fleet_intervals.csv'));
fprintf('Fleet: %d designs, %d and %d positive intervals, %d reserve reversals at opening limit 1.\n',n,count(1),count(2),reversals(1));
end

function b=terminalReserve(D,x,C)
b=x+zeros(1,size(D,2));
for j=2:size(D,1)
    b=min(C,b-(D(j,:)-D(j-1,:)));
end
end

function compareRoads(F,T,out)
fleet=sortrows(F(F.Follower==0,:),{'Case','Method'});
T=sortrows(T,{'Case','Method'});
assert(height(T)==96 && numel(unique(T.Case))==16 && numel(unique(T.Method))==6);
assert(isequal(fleet(:,{'Case','Method'}),T(:,{'Case','Method'})) && all(isinf(fleet.NextCapacity)));
assert(max(abs(fleet.CapacityFrom-T.MinCapacity))<1e-10 && max(abs(fleet.MinOpening-T.MinOpeningAtMinCap))<1e-10);
roads=unique(T.Case); changes=zeros(numel(roads),4);
for j=1:numel(roads)
    q=T(T.Case==roads(j),:);
    a=q.MinCapacity(q.Method=="Stagewise"); b=q.MinCapacity(q.Method=="Interval");
    c=q.MinCapacity(q.Method=="ModeConsistentStage"); d=q.MinCapacity(q.Method=="CombinedMode");
    changes(j,:)=[a,b,c,d];
end
gain=changes(:,3)-changes(:,4);
assert(isequal(roads(gain>1e-6),["D01";"D03";"D05";"D08"]));
ind=roads=="D07"; drop=100*(1-changes(ind,3)/changes(ind,1));
assert(abs(drop-65.82)<.01 && abs(gain(ind))<1e-9);
report=addvars(array2table(changes,'VariableNames',{'Stagewise','Interval','ModeConsistentStage','CombinedMode'}),roads,'Before',1,'NewVariableNames','Case');
report.ExtraSaving=gain;
writetable(report,fullfile(out,'road_capacity_comparison.csv'));
fprintf('Archived 120-s frontiers: D07 path-consistency reduction %.2f%%; additional interval savings above 1e-6 on %d roads.\n',drop,nnz(gain>1e-6));
end

function compareTables(actual,reference,keys,metrics)
assert(isequal(actual(:,keys),reference(:,keys)));
for j=1:numel(metrics)
    a=actual.(metrics{j}); b=reference.(metrics{j});
    assert(all(a==b | abs(a-b)<1e-7),'Difference in %s',metrics{j});
end
end
