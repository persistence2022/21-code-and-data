function p = bladeProjection(data,coeff,factor,zeta,nq,yaw)
arguments
    data (:,5) double
    coeff (1,:) double
    factor (1,1) double {mustBePositive}
    zeta (1,1) double {mustBeNonnegative}
    nq (1,1) double {mustBeInteger,mustBePositive} = 8
    yaw (1,1) logical = false
end
x = data(:,1);
assert(all(diff(x)>0) && all(data(:,2:4)>0,'all') && all(isfinite(data),'all'),'Invalid span data')
h = diff(x);
L = x(end)-x(1);
mu = factor*data(:,2);
EI = data(:,3);
if yaw
    EI = EI.*cosd(data(:,5)).^2+data(:,4).*sind(data(:,5)).^2;
end
cf = [fliplr(coeff)/sum(coeff),0,0];
k = (1:nq-1)';
v = k./sqrt(4*k.^2-1);
[V,T] = eig(diag(v,1)+diag(v,-1));
a = (1+diag(T)')/2;
weight = h*(V(1,:).^2);
r0 = x(1:end-1);
r = r0+h*a;
z = (r-x(1))/L;
g = polyval(cf,z);
d = polyval(polyder(cf),z)/L;
d2 = polyval(polyder(polyder(cf)),z)/L^2;
m0 = mu(1:end-1);
dm = diff(mu);
rho = m0+dm*a;
flex = EI(1:end-1)+diff(EI)*a;
u = h*a;
sl = dm./h;
massOuter = flipud(cumsum(flipud(h.*(m0+dm/2))));
radialOuter = flipud(cumsum(flipud(h.*(r0.*m0+(m0.*h+r0.*dm)/2+dm.*h/3))));
Q = massOuter-m0.*u-sl.*u.^2/2;
T0 = radialOuter-r0.*m0.*u-(m0+sl.*r0).*u.^2/2-sl.*u.^3/3;
ip = @(s) sum(weight.*s,'all');
p.Mass = ip(rho);
p.H = ip(rho.*g);
p.M = ip(rho.*g.^2);
p.K = ip(flex.*d2.^2);
p.R = ip(T0.*d.^2);
p.S = p.R-p.M;
config=studySettings();
p.G = config.model.gravity_m_s2*ip(Q.*d.^2);
p.C = 2*zeta*sqrt(p.M*p.K);
p.L = L;
p.R0 = x(1);
p.Zeta = zeta;
p.MT = config.model.M_T_kg;
p.KT = config.model.K_T_N_m;
p.CT = config.model.C_T_N_s_m;
end
