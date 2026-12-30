function A = trialGrid(folder,stage)
cfg = fullfile(fileparts(fileparts(mfilename('fullpath'))),'input','candidates.csv');
T = readmatrix(cfg);
cfg=studySettings(); v=cfg.reference.speeds_rad_s(:)';
s=cfg.reference.inertance_ratio(:)';
switch string(stage)
    case "smoke"
        T = T([1 12 45 61],:);
        s = 1;
        N = 3; h = 0.02; refine = true;
    case "coarse"
        N = 4; h = 0.01; refine = false;
    case "primary"
        N = cfg.reference.mode_orders(1); h = cfg.reference.steps_rad_s(1); refine = true;
    case "fine"
        N = cfg.reference.mode_orders(2); h = cfg.reference.steps_rad_s(2); refine = true;
    otherwise
        error('Unknown stage')
end
A = [];
for j = 1:numel(s)
    p = bladeCase();
    p.mi = p.mi*s(j);
    for om = v
        [peak,at,idx] = peakScan(p,om,T(:,2:3),N,h,refine);
        A = [A;repmat([s(j) p.mi om N h],size(T,1),1),T,peak,at,idx];
    end
end
assert(all(isfinite(A),'all'))
fields=["collective","lower","upper","worst","one_input","one_output","isolated"];
writeResults(folder,"grid_"+string(stage),["ratio","inertance","Omega","N","step","id","k","d",fields,"omega_"+fields,"mode"],A)
end
