function modelChecks(folder)
p0 = bladeCase();
T = readmatrix(fullfile(fileparts(fileparts(mfilename('fullpath'))),'input','candidates.csv'));
t = readmatrix(fullfile(folder,'finite_element.csv'));
cases = ["primary","archiveShape","unscaled","archiveRaw","massMatched","projectedEI","damping"];
out = [];
b = [];
for j=[1:7,9:16]
    if j==1
        p = p0;
    elseif j<8
        p = bladeCase(cases(j));
    else
        p = p0;
    end
    for om=[.75,1,1.27]
        a = p;
        N = 6;
        switch j
            case 9
                a.G = 0; N = 2;
            case 10
                a.H = 0;
            case 11
                a.H = 0; a.G = 0; N = 0;
            case 12
                a.H = 0; a.G = 0; N = 0;
                a.A = 1356.3+2*a.mc*a.b;
                a.C = 0.01*sqrt(1356.3*70192.32950961970);
                a.S = 598.1864157526741;
                a.D = 70192.32950961970+a.b*a.kc;
            case 13
                a.H = 0; a.G = 0; N = 0;
                a.A = 1356.3+2*a.mc*a.b;
                a.C = 0.01*sqrt(1356.3*70192.32950961970);
                a.S = 0;
                a.D = a.A*(p.D+p.S*om^2)/p.A;
            case 14
                row=t(t(:,1)==1 & t(:,2)==om & t(:,3)==8,:);
                a.M=row(7); a.A=a.M+2*a.mc*a.b;
                a.K=row(8); a.S=0; a.D=a.K+a.b*a.kc;
                a.C=2*p.Zeta*sqrt(a.K*a.M);
            case 15
                a.D = a.D+a.K*.02/3;
            case 16
                data=readmatrix(fullfile(fileparts(fileparts(mfilename('fullpath'))),'input','tower5.csv'));
                q=bladeProjection([data,data(:,3),0*data(:,3)],[1.3850,-1.7684,3.0871,-2.2395,0.5357],1,0.01);
                a.MT=q.M+240000+56780+3*a.Mass;
                a.KT=q.K;
                a.CT=0.02*sqrt(a.MT*a.KT);
                if om==0.75
                    writeResults(folder,"tower_reference",["M","K","C","Hz"],[a.MT a.KT a.CT sqrt(a.KT/a.MT)/2/pi])
                end
        end
        if j==1
            x = bareBlade(a);
            [v,f] = peakScan(x,om,[1e5 1.2e5],8,.0025,true);
            b(end+1,:) = [om v f];
        end
        for ratio = [.95 1 1.07 1.14]
            q=a;
            q.mi = q.mi*ratio;
            [peak,at,idx] = peakScan(q,om,T(:,2:3),N,.01,true);
            v = fixedPoint(q,om);
            head = repmat([j ratio om N sqrt(v.lambda) v.spring],size(T,1),1);
            out=[out;head T peak(:,[1:4,7]) at(:,4) idx];
        end
    end
    fprintf('Variant %d\n',j)
end
writeResults(folder,"variants",["case_id","ratio","Omega","N","locked","spring_star","id","k","d","collective","lower","upper","worst","isolated","freq","mode"],out)
fields=["collective","lower","upper","worst","one_input","one_output","isolated"];
writeResults(folder,"bare",["Omega",fields,"omega_"+fields],b)
end
