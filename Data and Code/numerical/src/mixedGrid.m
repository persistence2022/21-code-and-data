function out = mixedGrid(folder,level)
T = readmatrix(fullfile(fileparts(fileparts(mfilename('fullpath'))),'input','candidates.csv'));
cfg=studySettings(); v=cfg.reference.speeds_rad_s(:)';
s=cfg.reference.inertance_ratio(:)';
modes = cfg.reference.patterns;
N=cfg.reference.mixed_orders(1);h=cfg.reference.mixed_steps(1);
switch string(level)
    case "smoke"
        T = T([1 19 20 44 60],:);
        N=4;h=.02;s=1.07;
    case "fine"
        N=cfg.reference.mixed_orders(2);h=cfg.reference.mixed_steps(2);
    case "primary"
    otherwise
        error('Unknown stage')
end
out = [];
for b = 1:size(modes,1)
    for j = 1:numel(s)
        p = bladeCase();
        p.mi = p.mi*s(j);
        for om = v
            [peak,at] = mixedPeak(p,om,T(:,2:3),N,h,modes(b,:),true);
            out = [out;repmat([b modes(b,:) s(j) p.mi om N h],size(T,1),1),T,peak,at];
        end
        fprintf('Pattern %d ratio %.2f finished\n',b,s(j))
    end
end
assert(all(isfinite(out),'all'))
writeResults(folder,"mixed_"+string(level),["pattern","delta1","delta2","delta3","ratio","inertance","Omega","N","step","id","k","d","diagonal","operator","row_bound","omega_diagonal","omega_operator","omega_bound"],out)
end
