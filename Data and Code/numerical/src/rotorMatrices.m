function [M,C,K] = rotorMatrices(p,Omega,k,d,angle)
a = angle+(0:2)'*2*pi/3;
v = p.H*cos(a);
M = diag([p.A*ones(1,3),p.MT,(p.mi+2*p.mc)*ones(1,3)]);
M(1:3,4) = v;
M(4,1:3) = v';
M(1:3,5:7) = sqrt(p.b)*p.mc*eye(3);
M(5:7,1:3) = M(1:3,5:7)';
C = diag([p.C*ones(1,3),p.CT,d*ones(1,3)]);
C(4,1:3) = -2*p.H*Omega*sin(a)';
K = diag([p.D+p.S*Omega^2-p.G*cos(a);p.KT;(p.kc+k)*ones(3,1)]);
K(4,1:3) = -Omega^2*v';
K(1:3,5:7) = -sqrt(p.b)*p.kc*eye(3);
K(5:7,1:3) = K(1:3,5:7)';
end
