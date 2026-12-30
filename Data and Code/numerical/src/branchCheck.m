function branchCheck(folder)
B=readmatrix(fullfile(folder,'stationary.csv'));
A=readmatrix(fullfile(folder,'transition.csv'));
cfg=studySettings();out=[];check=[];bounds=[];
p=bladeCase();u=p;
for r=unique(B(:,2))'
    X=B(B(:,2)==r,:);
    p.mi=r*u.mi; t=p;t.G=0;
    for om=cfg.reference.speeds_rad_s(:)'
        [a,x,id]=peakScan(p,om,X(:,4:5),8,.005,true);
        [c,wa,it]=peakScan(t,om,X(:,4:5),2,.005,true);
        y=wa(:,4);
        hf=towerFormula(p,om,X(:,4),X(:,5),y);
        assert(max(abs(max(hf,[],2)*1e6./c(:,4)-1))<1e-10)
        out=[out;X(:,1:5) om+zeros(2,1) a(:,[1:4,7]) x(:,[1:3]) c(:,4) c(:,7) id it X(:,8)];
    end
end
for j=1:size(A,1)
    row=A(j,:);p.mi=row(3)*u.mi;
    p.G=0;if row(1)==1,p.H=0;else,p.H=u.H;end
    for om=cfg.reference.speeds_rad_s(:)'
        [a,x]=peakScan(p,om,row(4:5)*1e5,2,.0025,true);
        check=[check;row(1:3) om a(1:4) x(1:3) row(8)];
    end
    X=[zeros(3,3),repmat(row(4:5)*1e5,3,1),cfg.reference.speeds_rad_s(:)];
    [f,~]=encloseDesign(p,2,X,1e-4,row(1));
    bounds=[bounds;row(1:3) f(1:4) f(7)];
end
writeResults(folder,"stationary_check",["method","ratio","region","k","d","Omega","collective","lower","upper","worst","isolated","omega_C","omega_L","omega_U","tower","matched","mode","tower_mode","prediction"],out)
writeResults(folder,"transition_check",["method","transition","ratio","Omega","collective","lower","upper","worst","omega_C","omega_L","omega_U","prediction"],check)
writeResults(folder,"transition_bounds",["method","transition","ratio","peak","lower","upper","gap_pct","leaves"],bounds)
for r=unique(B(:,2))'
    for method=1:2
        s=out(out(:,1)==method & out(:,2)==r,:);
        assert(abs(max(s(:,17-method))/s(1,end)-1)<2e-6,'Inactive peak exceeds branch calculation')
    end
end
end
