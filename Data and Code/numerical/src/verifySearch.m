function verifySearch(folder)
p0 = bladeCase();
A = readmatrix(fullfile(folder,'continuous_search.csv'));
rows=[]; curves=[]; R=[]; HA=[];
for s=[.95,1,1.07,1.14]
    p=p0;p.mi=s*p.mi;
    pool=A(A(:,1)==s,:);
    sel=[];
    for method=1:3
        x=pool(pool(:,2)==method,:);
        [~,j]=min(x(:,6));
        sel(end+1,:)=x(j,:);
    end
    Z=sel(:,4:5);
    for om=[.75,1,1.27]
        [peaks,at]=peakScan(p,om,pool(:,4:5),8,.0025,true);
        q=p;q.G=0;
        [towers,tt]=peakScan(q,om,pool(:,4:5),2,.0025,true);
        R=[R;pool(:,1:5) om*ones(size(pool,1),1) peaks(:,7) towers(:,4) peaks(:,4) at(:,4) tt(:,4)];
        [h1,o1]=mixedPeak(p,om,Z,7,.005,[.02 -.01 -.01],true);
        [h2,o2]=mixedPeak(p,om,Z,7,.005,[.02 0 0],true);
        HA=[HA;sel(:,1:5) om*ones(3,1) h1 h2 o1(:,2) o2(:,2)];
    end
    for om=linspace(.75,1.27,53)
        [peak,at,idx]=peakScan(p,om,Z,6,.01,true);
        rows=[rows;sel(:,1:5) om*ones(3,1) peak(:,[1:4,7]) at(:,[1:4,7]) idx];
        if ismember(round(om*100),[75 100 127]) && ismember(s,[1 1.07 1.14])
            x=(5:.005:9)';
            for l=[1 3]
                [gain,U]=sectorGain(p,om,Z(l,1),Z(l,2),x,8);
                v=p;v.G=0;
                alt=sectorGain(v,om,Z(l,1),Z(l,2),x,2);
                side=sqrt(max(0,1-abs(reshape(U(:,9,:),numel(x),3)).^2./gain(:,1:3).^2));
                curves=[curves;repmat([s l om],numel(x),1) x gain*1e6 alt(:,1:3)*1e6 side];
            end
        end
    end
    fprintf('Continuous design checked %.2f\n',s)
end
keys=["ratio","method","start","k","d","Omega"];
m=["collective","lower","upper","worst","isolated"];
writeResults(folder,"continuous_verification",[keys,"isolated","tower","worst","omega_worst","omega_tower"],R)
writeResults(folder,"speed_sweep",[keys m "omega_"+m "mode"],rows)
writeResults(folder,"continuous_mixed",[keys "diag_mean0" "op_mean0" "bound_mean0" "diag_one" "op_one" "bound_one" "omega_mean0" "omega_one"],HA)
writeResults(folder,"channel_curves",["ratio","method","Omega","omega","collective","lower","upper","worst","one_input","one_output","isolated","tower0","towerL","towerU","side0","sideL","sideU"],curves)
end
