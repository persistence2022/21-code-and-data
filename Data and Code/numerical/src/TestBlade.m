classdef TestBlade < matlab.unittest.TestCase
    methods (Test)
        function quadraticBeam(t)
            mu = 7; E = 1111; L = 8; R = 2;
            data = [R mu E E 0;R+L mu E E 0];
            p = bladeProjection(data,1,1,0);
            exact = [mu*L,mu*L/3,mu*L/5,4*E/L^3,mu*(4*L/15+R/3),9.81*mu/3];
            t.verifyEqual([p.Mass p.H p.M p.K p.R p.G],exact,AbsTol=1e-11)
        end
        function noAttachment(t)
            p = bladeCase();
            q = bareBlade(p);
            w = (5:0.04:9)';
            base = p.K+p.S*1.27^2-p.M*w.^2+1i*p.C*w;
            t.verifyEqual(impedance(q,1.27,1,1,w),base,AbsTol=1e-9)
        end
        function lockedLimit(t)
            p = bladeCase();
            t.verifyEqual(impedance(p,1,Inf,1,7),p.D+p.S-49*p.A+7i*p.C,AbsTol=1e-9)
        end
        function schur(t)
            p = bladeCase();
            [M,C,K] = rotorMatrices(p,1.13,50000,120000,pi/2);
            H = K+7i*C-49*M;
            x = H([1 5],[1 5])\[1;0];
            t.verifyEqual(1/impedance(p,1.13,50000,120000,7),x(1),AbsTol=1e-15)
        end
        function fixed(t)
            p = bladeCase();p.mi=p.mi*1.14;p.C=0;
            f = fixedPoint(p,1.27);
            t.verifyGreaterThan(f.spring,0)
            t.verifyGreaterThan(p.mi,f.threshold)
            z = abs(impedance(p,1.27,f.spring,[8e4;2.1e5],f.nodes));
            t.verifyEqual(z,repmat(z(1),2,2),AbsTol=1e-8)
        end
        function symmetry(t)
            p = bladeCase();
            v = sectorGain(p,1.27,10000,80000,6.7,6);
            w = directLift(p,1.27,10000,80000,6.7,6);
            t.verifyEqual(v(1:6),w,AbsTol=1e-15)
        end
        function decoupled(t)
            p = bladeCase();p.H=0;p.G=0;
            v = sectorGain(p,1,0,150000,(5:0.02:9)',4);
            t.verifyEqual(v(:,1:6),repmat(v(:,7),1,6),AbsTol=1e-15)
        end
        function collective(t)
            p = bladeCase();p.G=0;
            v = sectorGain(p,1,0,150000,(5:0.02:9)',6);
            t.verifyEqual(v(:,1),v(:,7),AbsTol=1e-15)
        end
        function aliasFree(t)
            p = bladeCase();p.G=0;
            v = sectorGain(p,1,0,150000,(5:0.02:9)',2);
            w = sectorGain(p,1,0,150000,(5:0.02:9)',8);
            t.verifyEqual(v,w,AbsTol=1e-15)
        end
    end
end
