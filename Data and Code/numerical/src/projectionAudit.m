function projectionAudit(folder)
root = fullfile(fileparts(fileparts(mfilename('fullpath'))),'input');
cf = readmatrix(fullfile(root,'shapes.csv'));
cases = ["primary","archiveShape","unscaled","archiveRaw","massMatched","projectedEI","damping","dtu10"];
A = []; F = []; Q = [];
for j=1:numel(cases)
    p = bladeCase(cases(j));
    if j==8
        speeds = [0,9.6*2*pi/60];
    else
        speeds = [0,0.75,1,1.27];
    end
    for om=speeds
        hz = sqrt((p.K+p.S*om^2)/p.M)/2/pi;
        f = fixedPoint(p,om);
        if j==8
            f.threshold = NaN; f.spring = NaN; f.lambda = NaN;
        end
        A(end+1,:)=[j om p.L p.scale p.Mass p.M p.H p.K p.R p.S p.G p.C hz sqrt(f.lambda) f.threshold f.spring];
    end
end
for j=[1 8]
    p = bladeCase(cases(j));
    if j==8
        blade=readmatrix(fullfile(root,'blade10.csv')); c=cf(3,:);
        speeds=[0,9.6*2*pi/60];
    else
        blade=readmatrix(fullfile(root,'blade5.csv')); c=cf(1,:);
        speeds=[0,.75,1,1.27];
    end
    for v=[4 6 8 12]
        b=bladeProjection(blade,c,p.scale,p.Zeta,v);
        Q(end+1,:)=[j v b.M b.H b.K b.R b.G];
    end
    for om=speeds
        hz=sqrt((p.K+p.S*om^2)/p.M)/(2*pi);
        for div=[1,2,4,8]
            [f,m,mt,k,shape]=beamFrequency(blade,p.scale,div,om);
            phi=polyval([fliplr(c)/sum(c),0,0],(shape(:,1)-p.R0)/p.L);
            F(end+1,:)=[j om div size(shape,1)-1 f m mt k hz 100*(hz/f-1) max(abs(phi-shape(:,2)))];
        end
    end
end
B=readmatrix(fullfile(root,'blade5.csv'));
D=readmatrix(fullfile(root,'segments5.csv'));
X=interp1(B(:,1),B(:,2),D(:,1));
psi=polyval([fliplr(cf(1,:))/sum(cf(1,:)),0,0],(D(:,1)-1.5)/61.5);
writeResults(folder,"projection",["case_id","Omega","span","scale","blade_mass","M","H","K","R","S","G","C","bare_Hz","locked","threshold","spring_star"],A);
writeResults(folder,"finite_element",["case_id","Omega","subdivision","elements","FE_Hz","blade_mass","modal_mass","stiffness","rayleigh_Hz","difference_pct","max_shape_difference"],F);
writeResults(folder,"gauss_check",["case_id","order","M","H","K","R","G"],Q);
writeResults(folder,"integration",["segment_total","raw_distributed","scaled_distributed","segmented_raw","segmented_scaled","modal_segmented_scaled"],[sum(D(:,2)),trapz(B(:,1),B(:,2)),1.04536*trapz(B(:,1),B(:,2)),D(:,2)'*X,1.04536*D(:,2)'*X,1.04536*D(:,2)'*(X.*psi.^2)]);
end
