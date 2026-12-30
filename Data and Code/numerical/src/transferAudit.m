function transferAudit(folder,tol)
arguments
    folder
    tol=5e-5
end
R=readmatrix(fullfile(folder,'speed_sweep.csv'));
B=readmatrix(fullfile(folder,'global_bounds.csv'));
bounds=[];trace=[];
for s=[.95,1,1.07,1.14]
    p=bladeCase();p.mi=s*p.mi;
    f=B(B(:,1)==s & B(:,2)==3,:);
    for kind=1:3
        X=R(R(:,1)==s & R(:,2)==kind & ismember(round(R(:,6)*100),[75 100 127]),:);
        [a,b]=encloseDesign(p,8,X,tol,4);
        head=[s kind X(1,4:5)];
        bounds=[bounds;head a f(7:9) max(0,(a(1)/f(9)-1)*100) (a(1)/f(7)-1)*100 (a(2)/f(8)-1)*100];
        trace=[trace;repmat(head,size(b,1),1),b];
    end
end
writeResults(folder,"transfer_bounds",["ratio","method","k","d","gain","upper","evaluations","leaves","best","best_lower","best_upper","loss_lower_pct","loss_point_pct","loss_upper_pct"],bounds)
writeResults(folder,"transfer_bands",["ratio","method","k","d","Omega","sector","omega","peak","evaluated","upper","depth","evaluations","leaves","length"],trace)
end
