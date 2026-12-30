function globalAudit(folder,tol)
arguments
    folder
    tol = 5e-5
end
R=readmatrix(fullfile(folder,'speed_sweep.csv'));
trace=[];bars=[];
for s=[1.07,1.14,1,.95]
    p=bladeCase();p.mi=s*p.mi;
    for kind=[3 2 1]
        X=R(R(:,1)==s & R(:,2)==kind & ismember(round(R(:,6)*100),[75 100 127]),:);
        N=[0,2,8];
        [a,b]=encloseDesign(p,N(kind),X,tol,kind);
        head=[s kind N(kind) tol X(1,4:5)];
        bars=[bars;head a];
        trace=[trace;repmat(head,size(b,1),1),b];
        fprintf('Ratio %.2f method %d lower %.7f peak %.7f upper %.7f gap %.6f pct boxes %d\n',s,kind,a(2),a(1),a(3),a(4),a(7));
        writeResults(folder,"global_bounds",["ratio","method","N","tol","k","d","peak","lower","upper","gap_pct","depth","evaluations","leaves","area","mid_scan","freq_evals","freq_leaves"],bars);
        writeResults(folder,"global_bands",["ratio","method","N","tol","k","d","Omega","sector","omega","peak","evaluated","upper","depth","evaluations","leaves","length"],trace);
    end
end
assert(max(bars(:,10))<.05)
end
