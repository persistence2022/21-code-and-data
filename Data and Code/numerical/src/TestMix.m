classdef TestMix < matlab.unittest.TestCase
    methods (Test)
        function reduces(t)
            p = bladeCase();
            w = (5:0.01:9)';
            a = mixedGain(p,1.27,0,120000,w,5,[0 0 0]);
            b = sectorGain(p,1.27,0,120000,w,5);
            t.verifyEqual(a(:,1:4),b(:,1:4),AbsTol=1e-14)
            t.verifyEqual(a(:,5),b(:,4),AbsTol=1e-14)
        end
        function diagonalAndEigenvalue(t)
            p = bladeCase();
            [g,Q] = mixedGain(p,.75,100000,120069.947,6.7,6,[.02 -.02 0]);
            t.verifyEqual(g(5),sqrt(max(eig(Q))),AbsTol=1e-15)
            t.verifyGreaterThanOrEqual(g(6),g(5))
            t.verifyGreaterThan(g(5),g(4))
        end
        function cyclicShift(t)
            p = bladeCase();
            a = mixedGain(p,.75,100000,120069.947,(5:0.05:9)',6,[.02 -.02 0]);
            b = mixedGain(p,.75,100000,120069.947,(5:0.05:9)',6,[0 .02 -.02]);
            t.verifyEqual(a,b,AbsTol=1e-14)
        end
        function uniform(t)
            p = bladeCase();
            a = mixedGain(p,1.27,0,120000,(5:0.05:9)',5,[.02 .02 .02]);
            p.D = p.D+0.02*p.K;
            b = sectorGain(p,1.27,0,120000,(5:0.05:9)',5);
            t.verifyEqual(a(:,5),b(:,4),AbsTol=1e-14)
        end
    end
end
