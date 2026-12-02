function [m,S,pr,c] = tits_setup(N,caseRow)
% Load the article's plant, geometry and storage in SI coordinates.
m=run_tits_strong_reference('model');
m.cert.gw=m.p.gw;
root=fileparts(mfilename('fullpath'));
frozen=load(fullfile(root,'inputs','frozen_control.mat'),'p');
m.K=frozen.p.K;
assert(isequal(size(m.K),[2 12]));
if nargin==0,return;end
if nargin<2
    caseRow=table2struct(readtable(fullfile(root,'inputs','simulation_cases.csv')));
    caseRow=caseRow(1);
end
if isfield(caseRow,'Design')
    design=caseRow.Design;
    m.K=design.K;m.cert.P=design.P;m.cert.gp=design.gp;m.cert.gw=design.gw;
end
p=m.p;
p.h=caseRow.Headway_s;
if isfield(caseRow,'CommandLimit_mps2'),p.qmax=caseRow.CommandLimit_mps2;end
if isfield(caseRow,'SlewLimit_mps3'),p.rate=caseRow.SlewLimit_mps3;end
p.tauMin=caseRow.MinDelay_s;
p.tauMax=.18;
p.delayOffset=p.tauMin-.10;
p.Hor=min(min(p.d),floor(p.tauMin/p.T+1e-10));
assert(p.Hor>0 && p.Hor<=6 && p.tauMax/p.T<=9+1e-10);
% Linear map from acceleration endpoints to (e^+,r^+).
[state,~]=m.advance(p,zeros(4,12),eye(4),zeros(4,1));
p.portMap=state(:,1:2);
m.p=p;
i=(0:N-1)';
mass=[20000;24000;28000;22000];
pr=struct('mass',mass(mod(i,4)+1)*caseRow.MassScale, ...
    'tc',caseRow.ChamberMultiplier*ones(N,1), ...
    'heat',ones(N,1),'cool',ones(N,1),'amb',37.5*ones(N,1), ...
    'grade',caseRow.DownhillGrade*ones(N,1), ...
    'bias',caseRow.DelayBias_s*ones(N,1), ...
    'amp',caseRow.LeaderAmplitude_mps2*ones(N,1), ...
    'phase',caseRow.LeaderPhase_rad*ones(N,1), ...
    'first',i==0,'front',max(1,i),'stock',false(N,1));
S=struct('x',[.1+zeros(N,1),zeros(N,11)],'v',22+zeros(N,1), ...
    'th',caseRow.InitialTemp_C+mod(i,4),'P',caseRow.InitialPressure_bar+zeros(N,1));
c=ones(N,1);
end
