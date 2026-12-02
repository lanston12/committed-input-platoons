function [F,T,Z]=run_frozen_resource_frontiers(out,quick)
if nargin<2,quick=false;end
cases=readtable(fullfile(fileparts(mfilename('fullpath')),'inputs','simulation_cases.csv'),'TextType','string');
duration=120;if quick,cases=cases([7 10],:);duration=3;end
ff=cell(height(cases),1);tt=ff;zz=ff;aa=ff;checks=ff;
for road=1:height(cases)
    [ff{road},tt{road},zz{road},aa{road},checks{road}]=oneRoad(table2struct(cases(road,:)),duration);
    fprintf('Resource frontiers %s (original, tight, interval, combined, mode, combined mode):%s\n',cases.Case(road),sprintf(' %.8g',tt{road}.MinCapacity));
end
F=vertcat(ff{:});T=vertcat(tt{:});Z=vertcat(zz{:});
writetable(F,fullfile(out,'continuous_certificate_frontiers.csv'));
writetable(T,fullfile(out,'tight_stagewise_comparison.csv'));
writetable(Z,fullfile(out,'resource_bottleneck_decomposition.csv'));
writetable(vertcat(aa{:}),fullfile(out,'resource_critical_intervals.csv'));
writetable(vertcat(checks{:}),fullfile(out,'mode_consistency_checks.csv'));
end

function [F,T,Z,I,check]=oneRoad(row,duration)
[m,S,pr,c]=tits_setup(4,row);N=4;H=m.p.Hor;T0=m.p.T;J=round(duration/(T0*H));bt=T0*H;
names=["Stagewise","TightStage","Interval","Combined","ModeConsistentStage","CombinedMode"];
count=numel(names);oneStep=0;multiStep=0;ambiguous=0;pathCount=0;
prices=zeros(N,H+1,H+1,J,count);D=zeros(N,H+1,J,count);G=D;B=zeros(N,J,count);K=B;guard=false(N,J);
trace=cell(J,1);obs=zeros(N,H,J);actual=obs;U=zeros(N,H,J);energy=0;
for j=1:J
    t=(j-1)*bt;lead=m.lead(t,pr);[y,~,~]=m.step(m.p,S,pr,m.grade(t,pr),t,c);
    U(:,:,j)=tits_clipped_block(m,S,pr,c,t,y(:,[1 3]),.1375);
    trace{j}=struct('S',S,'c',c,'lead',lead);
    tube=tits_tube(m,S,pr,t,lead,c);r=tits_receipt(m,tube,U(:,:,j));guard(:,j)=r.guard;
    std=reshape(r.book,N,H+1,H+1);tel=reshape(r.interval,N,H+1,H+1);
    [tight,mc]=tits_correlated_stagewise(m,tube,U(:,:,j),std);
    cm=min(mc,tel);
    mats={std,tight,tel,min(tight,tel),mc,cm};
    for len=1:H
        k=1:H+1-len;
        ix=sub2ind([H+1 H+1],k,k+len);
        saving=max(mc(:,ix)-cm(:,ix),[],'all');
        if len==1,oneStep=max(oneStep,saving);else,multiStep=max(multiStep,saving);end
    end
    for l=1:H
        tj=t+(l-1)*T0;l0=m.lead(tj,pr);l1=m.lead(tj+T0,pr);
        previous=c;
        assert(all(S.th>=tube.state{l}.thL-1e-9 & S.th<=tube.state{l}.thU+1e-9));
        [S,c,q]=tits_step(m,S,c,pr,tj,U(:,l,j),[l0(1),l1(1)]);
        edges=tube.edge{l};idx=sub2ind([N 2 2],(1:N)',previous,c);
        assert(all(edges(idx)));
        ambiguous=ambiguous+sum(all(tube.mode{l+1},2));
        actual(:,l,j)=q.debit;obs(:,l,j)=q.observed;energy=energy+sum(q.energy);
    end
    dc=[zeros(N,1),cumsum(actual(:,:,j),2)];
    for s=1:count
        A=mats{s};prices(:,:,:,j,s)=A;
        B(:,j,s)=max(reshape(A(:,1,:),N,H+1),[],2);K(:,j,s)=max(A,[],[2 3]);
        pd=zeros(N,H+1);pg=pd;
        for l=1:H
            assert(all(dc(:,l+1)-dc(:,1:l)<=A(:,1:l,l+1)+5e-7,'all'));
            pd(:,1:l)=pd(:,1:l)+obs(:,l,j);pg(:,1:l)=max(0,pg(:,1:l)+obs(:,l,j));
            pd(:,l+1)=A(:,1,l+1);pg(:,l+1)=max(A(:,1:l+1,l+1),[],2);
        end
        D(:,:,j,s)=pd;G(:,:,j,s)=pg;
    end
end
exact=[zeros(N,1),cumsum(reshape(actual,N,[]),2)];realDraw=max(exact-cummin(exact,2),[],'all');
F=table;T=table;Z=table;I=table;
for s=1:count
    [fleet,ind]=tits_complete_frontier(B(:,:,s),K(:,:,s),D(:,:,:,s),G(:,:,:,s),guard);
    assert(~isempty(fleet));C=fleet(1,1);opening=fleet(1,2);
    % Independent forward decisions at capacity and opening transitions.
    checkCaps=unique([0;2;fleet(:,1);max(0,fleet(:,1)-1e-6);fleet(:,1)+1e-6]);
    for cap=checkCaps'
        req=frontValue(fleet,cap);budgets=unique([0,cap,max(0,min(req,cap)-1e-6),min(cap,req)]);
        for b0=budgets
            b=b0+zeros(N,1);pass=true;
            for k=1:J
                if any(~guard(:,k) | B(:,k,s)>b+2e-11 | K(:,k,s)>cap+2e-11),pass=false;break;end
                b=max(min(b-D(:,:,k,s),cap-G(:,:,k,s)),[],2);
            end
            assert(pass==(isfinite(req) && b0+2e-11>=req));
        end
    end
    for unit=0:N
        if unit==0,P=fleet;else,P=ind{unit};end
        n=size(P,1);
        f=table(repmat(string(row.Case),n,1),repmat(names(s),n,1),unit+zeros(n,1), ...
            P(:,1),[P(2:end,1);inf],P(:,2),'VariableNames',strsplit('Case Method Follower CapacityFrom NextCapacity MinOpening'));
        F=[F;f]; %#ok<AGROW>
    end
    % Identify the smallest issue headroom at the minimum feasible full cap.
    b=C+zeros(N,1);slack=zeros(N,J);useCap=false(N,J);entry=slack;
    for j=1:J
        head=b-B(:,j,s);cap=C-K(:,j,s);
        slack(:,j)=min(head,cap);useCap(:,j)=cap<head;entry(:,j)=b;
        b=max(min(b-D(:,:,j,s),C-G(:,:,j,s)),[],2);
    end
    assert(min(slack,[],'all')>=-2e-7);
    meaningful=B(:,:,s)>1e-9 | K(:,:,s)>1e-9;
    key=slack;if any(meaningful,'all'),key(~meaningful)=inf;end
    [~,order]=sort(key(:));visited=[];
    for idx=order'
        [i,j]=ind2sub([N J],idx);
        if ismember(j,visited),continue;end
        visited(end+1)=j; %#ok<AGROW>
        a=squeeze(prices(i,:,:,j,s));kind="prefix";ii=1;
        if useCap(i,j)
            kind="capacity";[~,nr]=max(a(:));[ii,l]=ind2sub(size(a),nr);
        else
            [~,l]=max(a(1,:));
        end
        q=trace{j};[cuts,~]=tits_branches(m,q.S,pr,(j-1)*bt,q.lead,q.c);
        tb=tits_tube(m,q.S,pr,(j-1)*bt,q.lead,q.c);
        ambiguousNodes=cellfun(@(z)sum(z(i,:))>1,tb.mode);
        v=reshape(U(i,:,j),H,1);branchLower=0;
        for h=1:size(cuts.j,3)
            dev=[0;m.value(cuts.A(:,:,:,i,h),cuts.g(:,:,i,h),cuts.j(:,i,h),v)];
            branchLower=max(branchLower,max(dev-cummin(dev)));
            for e=2:H+1
                assert(all(dev(e)-dev(1:e-1)<=a(1:e-1,e)+5e-7));
            end
        end
        r=table(string(row.Case),names(s),numel(visited),i,j,(j-1)*bt,kind,ii-1,l-1,C,entry(i,j), ...
            B(i,j,s),K(i,j,s),slack(i,j),branchLower,q.S.th(i),q.S.P(i),sum(ambiguousNodes),'VariableNames', ...
            strsplit('Case Method Rank Follower Block Time_s Constraint StartStep EndStep MinCapacity InheritedLower BlockPrefix BlockCapacity Slack SampledFixedPlanCapacityLower Temperature_C Pressure_bar AmbiguousEndpoints'));
        Z=[Z;r]; %#ok<AGROW>
        if numel(visited)==1
            if names(s)=="ModeConsistentStage"
                receipt=tits_receipt(m,tb,U(:,:,j));
                original=reshape(receipt.book,N,H+1,H+1);
                [~,modeBounds,edgeWeights]=tits_correlated_stagewise(m,tb,U(:,:,j),original);
                pathCount=tits_verify_mode_paths(tb,edgeWeights,modeBounds);
            end
            for e=2:H+1
                for h=1:e-1
                    values=reshape(prices(i,h,e,j,:),1,count);
                    exactLocal=sum(actual(i,h:e-1,j));
                    irow=table(string(row.Case),names(s),i,j,(j-1)*bt,h-1,e-1,exactLocal,values(1),values(2),values(3),values(4),values(5),values(6),sum(ambiguousNodes(h+1:e-1)), ...
                        'VariableNames',strsplit('Case CriticalMethod Follower Block Time_s StartStep EndStep RealizedDebit Stagewise TightStage Interval Combined ModeConsistentStage CombinedMode AmbiguousInteriorEndpoints'));
                    I=[I;irow]; %#ok<AGROW>
                end
            end
        end
        if numel(visited)>=min(3,J),break;end
    end
    fixed=frontValue(fleet,2);
    t=table(string(row.Case),names(s),C,opening,fixed,realDraw,sqrt(energy/(N*duration)), ...
        size(fleet,1),'VariableNames',strsplit('Case Method MinCapacity MinOpeningAtMinCap MinOpeningAt2 RealizedMaxDraw RMS_m Breakpoints'));
    T=[T;t]; %#ok<AGROW>
end
check=table(string(row.Case),J,N*J*H,ambiguous,pathCount,N*H*(H+1)/2,oneStep,multiStep, ...
    'VariableNames',strsplit('Case Blocks RealizedEdges AmbiguousFollowerEndpoints EnumeratedFullPaths EnumeratedSubintervals MaxOneStepGain MaxMultistepGain'));
end
function b=frontValue(P,C)
idx=find(P(:,1)<=C,1,'last');if isempty(idx),b=inf;else,b=P(idx,2);end
end
