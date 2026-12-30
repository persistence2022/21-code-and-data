function p = bladeCase(mode)
if nargin<1
    mode = "primary";
end
base = fullfile(fileparts(fileparts(mfilename('fullpath'))),'input');
A = readmatrix(fullfile(base,'blade5.csv'));
cf = readmatrix(fullfile(base,'shapes.csv'));
cfg=studySettings(); cfg=cfg.model;
q = 1;
s = cfg.scale5;
z = cfg.zeta5;
twist = false;
switch string(mode)
    case "primary"
    case "archiveShape"
        q = 2;
    case "unscaled"
        s = 1;
    case "archiveRaw"
        q = 2;
        s = 1;
    case "massMatched"
        s = 17740/trapz(A(:,1),A(:,2));
    case "projectedEI"
        twist = true;
    case "damping"
        z = 0.005;
    case "dtu10"
        A = readmatrix(fullfile(base,'blade10.csv'));
        q = 3;
        s = 1;
        z = 0.03;
    otherwise
        error('Unknown blade case')
end
p = bladeProjection(A,cf(q,:),s,z);
if twist
    p = bladeProjection(A,cf(q,:),s,z,8,true);
end
if q==3
    p.MT=NaN; p.KT=NaN; p.CT=NaN;
end
p.b = cfg.beta_in*cfg.beta_out;
p.mc = cfg.cable_density*pi*(cfg.diameter_m/2)^2*p.L/6;
p.kc = cfg.E_Pa*pi*(cfg.diameter_m/2)^2/p.L;
p.mi = cfg.mi_kg;
p.A = p.M+2*p.b*p.mc;
p.D = p.K+p.b*p.kc;
p.scale = s;
p.case = string(mode);
end
