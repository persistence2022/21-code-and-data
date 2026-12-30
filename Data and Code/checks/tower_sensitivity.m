function tower_sensitivity(folder)



root = fileparts(mfilename('fullpath'));
source = fullfile(fileparts(root),'numerical');
addpath(fullfile(source,'src'),'-begin');
if ~isfolder(folder), mkdir(folder); end
assert(strcmp(which('peakScan'),fullfile(source,'src','peakScan.m')))
p0 = bladeCase();
input = fullfile(source,'input');
T = readmatrix(fullfile(input,'candidates.csv'));
ws = readmatrix(fullfile(input,'tower5.csv'));
report = readmatrix(fullfile(root,'tower_stiffness.csv'));
assert(isequal(size(ws),[11,3]) && isequal(size(T),[64,3]))
assert(max(abs(report(:,1)*87.6-ws(:,1))) < 1e-12 && all(ws(:,2)==report(:,2)))
assert(all(abs(ws(:,3)-report(:,3))<=5e6))
m = [1.385,-1.7684,3.0871,-2.2395,0.5357];
cfg = studySettings();
assert(isequal([p0.MT,p0.KT,p0.CT],[cfg.model.M_T_kg,cfg.model.K_T_N_m,cfg.model.C_T_N_s_m]))
rows = zeros(2,7);
for j=1:2
    q = ws;
    if j==2, q(:,3) = report(:,3); end
    x = [q,q(:,3),zeros(11,1)];
    v = bladeProjection(x,m,1,0.01);
    w = bladeProjection(x,m,1,0.01,16);
    assert(max(abs([v.M/w.M,v.K/w.K]-1))<1e-12)
    a = p0;
    a.MT = v.M+240000+56780+3*a.Mass;
    a.KT = v.K;
    a.CT = 0.02*sqrt(a.MT*a.KT);
    rows(j,:) = [j,v.M,a.MT,a.KT,a.CT,sqrt(a.KT/a.MT)/2/pi,a.Mass];
    models(j) = a;
end
assert(rows(1,3)==rows(2,3) && rows(1,4)~=rows(2,4))
writeResults(folder,"tower_parameters",["input","tower_mass_kg","assembly_mass_kg","stiffness_Npm","damping_Nspm","frequency_Hz","blade_mass_kg"],rows)
fprintf('Matched stations and projected coefficients checked\n')

for j=1:2
    a=models(j);
    a.mi=a.mi*1.07;
    [peaks,at,idx]=peakScan(a,1.0,T([1,64],2:3),6,.05,true);
    assert(isequal(size(peaks),[2,7]) && all(isfinite([peaks,at,idx]),'all'))
    assert(all(ismember(idx,[1,2,3])) && all(peaks(:,4)>0))
end
fprintf('Small matched run passed\n')
out=zeros(1536,12);
i=0;
for j=1:2
    for om=[.75,1,1.27]
        for ratio=[.95,1,1.07,1.14]
            q=models(j);
            q.mi = q.mi*ratio;
            [peaks,at,idx] = peakScan(q,om,T(:,2:3),6,.01,true);
            out(i+(1:64),:)=[repmat([j,ratio,om],64,1),T,peaks(:,1:4),at(:,4),idx];
            i=i+64;
        end
        fprintf('Input %d, speed %g, four inertances completed\n',j,om)
    end
end
assert(i==1536 && all(isfinite(out),'all') && all(out(:,10)>0))
writeResults(folder,"tower_peaks",["input","ratio","Omega","id","k","d","collective","lower","upper","worst","freq","mode"],out)
fprintf('Two stiffness tables and all 768 matched design points completed\n')
end
