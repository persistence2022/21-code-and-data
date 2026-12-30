classdef TestBeam < matlab.unittest.TestCase
    methods (Test)
        function uniformCantilever(t)
            d=[0 100 1.3e8 1.3e8 0;30 100 1.3e8 1.3e8 0];
            [f,m] = beamFrequency(d,1,32,0);
            a=fzero(@(a)cos(a)*cosh(a)+1,[1.5 2]);
            t.verifyEqual(f,a^2/(2*pi)*sqrt(d(1,3)/d(1,2)/30^4),AbsTol=1e-7)
            t.verifyEqual(m,3000,AbsTol=1e-8)
        end
        function passivity(t)
            p=bladeCase();
            x=fixedPoint(p,1.0);
            p.mi=x.threshold;
            y=fixedPoint(p,1.0);
            t.verifyEqual(y.spring,0,AbsTol=1e-7)
        end
    end
end
