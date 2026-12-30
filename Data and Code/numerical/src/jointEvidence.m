function jointEvidence(folder)
p=bladeCase();
b1=.047291655534648;
b2=.009559727689317;
eta=sqrt(b1*b2);
base=fullfile(fileparts(fileparts(mfilename('fullpath'))),'input');
Q=readmatrix(fullfile(base,'chord5.csv'));
cf=readmatrix(fullfile(base,'shapes.csv'));
x=linspace(p.R0,p.R0+p.L,50001)';
c=interp1(Q(:,1),Q(:,2),min(max(x,Q(1,1)),Q(end,1)));
dd=polyval(polyder(polyder([fliplr(cf(1,:)),0,0])),(x-p.R0)/p.L)/p.L^2;
gb=trapz(x,abs(dd).*c);
writeResults(folder,"coupling_screen",["beta1","beta2","beta_equivalent","u_scale","chord_envelope","half_chord","constant_arm_m","peak_chord_m"],[b1 b2 eta sqrt(b2/b1) gb trapz(x,dd.*c)/2 eta/trapz(x,dd) max(c)]);
out=[];
for E=[1.95e11,2.10e11]
    for beta=[.0199,eta,b1,gb/2,.199]
        for d=[10,20,30,40]
            a=p;
            a.b=beta^2;
            a.mc=7850*pi*(d/2000)^2*p.L/6;
            a.kc=E*pi*(d/2000)^2/p.L;
            a.A=a.M+2*a.b*a.mc;
            a.D=a.K+a.b*a.kc;
            for om=[.75,1,1.27]
                f=fixedPoint(a,om);
                out(end+1,:)=[E,beta,d,om,a.mc,a.kc,f.threshold,f.spring,sqrt(f.lambda)];
            end
        end
    end
end
writeResults(folder,"coupling_effect",["E","beta","diameter_mm","Omega","mc","kc","threshold","spring_star","locked"],out)
pub=[10 5509 2746 0.5 0.5;20 21900 9122 5 .5;30 49440 45850 5 5;40 86880 76820 5 5];
m=1412.63;
fwd=[];inv=[];
loss=@(beta)std(inverse(beta,pub(:,2),pub(:,3),pub(:,1),m),1);
[bh,sig]=fminbnd(loss,0,.25,optimset('TolX',1e-13,'Display','off'));
for b=[.199,.0199,eta,bh]
    for i=1:size(pub,1)
        row=pub(i,:);
        kc=1.95e11*pi*(row(1)/2000)^2*61.5^(-1);
        mc=7850*pi*(row(1)/2000)^2*61.5/6;
        K=inverse(b,row(2),row(3),row(1),m);
        Klo=inverse(b,row(2)+row(4),row(3)-row(5),row(1),m);
        Khi=inverse(b,row(2)-row(4),row(3)+row(5),row(1),m);
        inv(end+1,:)=[b,row(1),row(2),row(3),K,Klo,Khi];
        if K>0
            q=p;q.M=m;q.K=K;q.b=b*b;q.mc=mc;q.kc=kc;q.mi=row(2);q.S=0;q.D=K+b*b*kc;q.A=m+2*mc*b*b;
            f=fixedPoint(q,0);
            [k,d]=published(m,K,b,mc,kc,row(2));
            d3=sqrt(2*(b*(kc+mc*f.lambda))^2*(q.A*(q.mi+2*mc)-q.b*mc^2)/(q.A^2*f.lambda));
            fwd(end+1,:)=[b,row(1),K,k,d,f.spring,d3,abs(k-f.spring),abs(d-d3)];
        end
    end
end
writeResults(folder,"table_inversion",["beta","diameter_mm","inertance","spring","implied_K","K_low","K_high"],inv)
writeResults(folder,"equivalence",["beta","diameter_mm","positive_K","published_k","published_d","compact_k","compact_d","abs_err_k","abs_err_d"],fwd)
writeResults(folder,"inverse_fit",["beta","sd_K","mean_K"],[bh,sig,mean(inverse(bh,pub(:,2),pub(:,3),pub(:,1),m))])
assert(max(fwd(:,8))<1e-6 && max(fwd(:,9))<1e-5)
end
function K=inverse(b,mi,k,diam,m)
mc=7850*pi*(diam/2000).^2*61.5/6;
kc=1.95e11*pi*(diam/2000).^2/61.5;
A=m+2*mc*b^2;
K=A.*(k+kc+b*b*mc.*kc./A)./(mi+2*mc-b*b*mc.^2./A)-b*b*kc;
end
function [k,d]=published(m,K,b,mc,kc,mi)
u=mc/m;v=mi/m;wb=K/m;wc=kc/mc;y=b*b;
g=-3*y*y*u^3*wc+y*u^2*(wc*(2*y*v-3)+3*wb)+u*(2*wb*(y*v+1)+wc*(y*v-1))+v*wb;
k=mi*g/(v*(2*u*y+1)^2);
chi=sqrt(v*(2*y*u+1)*(y*u*wc+wb)*((2*u+3*y*u^2+v+2*y*u*v)*wb-(1+3*y*u+3*y^2*u^2-y*v-2*y^2*u*v)*u*wc));
z=b*u*(wc*(3*y*u+1)+wb)*sqrt(1.5*y*u^2+y*u*v+u+.5*v)/chi;
d=2*z*sqrt(mi*k);
end
