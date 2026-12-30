function additionalCases(folder,smoke)
if nargin<2,smoke=false;end
c=studySettings();
T=readmatrix(fullfile(fileparts(fileparts(mfilename('fullpath'))),'input','candidates.csv'));
if smoke,T=T([19,44,60],:);end
out=[];summary=[];checks=[];
for tag=[5 10]
    [q,x,v]=scaledRotor(tag);
    if tag==5
        ratios=c.nonprimary.ratios_new(:)';
        v=c.nonprimary.speeds_new(:)';
    else
        ratios=c.reference.inertance_ratio(:)';
    end
    if smoke,ratios=ratios(1);v=v(end);end
    y=T(:,2:3).*x(2:3);
    band=c.reference.carrier_rad_s(:)'*x(4);
    summary=[summary;tag q.L q.Mass q.M q.H q.K q.S q.G q.C q.MT q.KT q.CT sqrt(q.K/q.M)/(2*pi) sqrt(q.KT/q.MT)/(2*pi) q.mi q.mc q.kc sqrt(4*q.kc*q.L/(c.model.E_Pa*pi)) sqrt(q.b) x band];
    for ratio=ratios
        p=q; p.mi=q.mi*ratio;
        for om=v
            a=p;a.G=0;
            [r,wa]=peakScan(a,om,y,2,.0025*x(4),true,band);
            for N=[6,8]
                [z,w,idx]=peakScan(p,om,y,N,.005*x(4)*2^((6-N)/2),true,band);
                out=[out;repmat([tag ratio om N],size(T,1),1) T(:,1) y z(:,7) r(:,4) z(:,1:4) w(:,4) idx wa(:,4)];
            end
            [~,j]=min(z(:,4));
            [~,sol]=directLift(p,om,y(j,1),y(j,2),w(j,4),8);
            ref=sectorGain(p,om,y(j,1),y(j,2),w(j,4),8);
            F=exp(2i*pi/3*(0:2)'*[0,1,-1])/sqrt(3);
            g=vecnorm(sol*F,2,1);
            checks=[checks;tag ratio om T(j,1) w(j,4) max(abs(g./ref(1:3)-1)) norm(sol,2)/ref(4)-1];
        end
    end
    fprintf('Completed %d MW grid extension\n',tag)
end
writeResults(folder,"new_grids",["MW","ratio","Omega","N","id","k","d","isolated","tower","collective","lower","upper","worst","frequency","mode","omega_tower"],out)
writeResults(folder,"rotors",["MW","span","total","M","H","K","S","G","C","MT","KT","CT","blade_Hz","tower_Hz","mi","mc","kc","diameter_m","beta","m_scale","k_scale","d_scale","frequency_scale","band_low","band_high"],summary)
writeResults(folder,"new_matrix",["MW","ratio","Omega","id","frequency","err_channels","err_operator"],checks)
assert(max(abs(checks(:,6:7)),[],'all')<c.checks.pencil_identity_relative)
end
