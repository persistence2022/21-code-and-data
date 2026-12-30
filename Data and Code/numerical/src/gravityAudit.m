function gravityAudit(folder)
R=readmatrix(fullfile(folder,'speed_sweep.csv'));
out=[]; w=(5:.005:9)'; N=8; n=-N:N; ev=mod(n,2)==0;od=~ev;
H=diag(ones(2*N,1),1)+diag(ones(2*N,1),-1);
q=bladeCase(); q.G=0;
W=H(ev,od);
p=bladeCase(); r=[0 1 -1]; a=p.G/2;
fn=@(Y) reshape(sqrt(sum(abs(Y).^2,[1 2])),[],1);
for ratio=[.95,1,1.07,1.14]
    for method=1:3
        X=R(R(:,1)==ratio & R(:,2)==method & ismember(round(R(:,6)*100),[75 100 127]),:);
        k=X(1,4);d=X(1,5);p.mi=82912.09757158830*ratio;q.mi=p.mi;
        for om=X(:,6)'
            [G,U]=sectorGain(p,om,k,d,w,N);
            for t=1:3
                Z=sectorInverse(q,om,k,d,w,N,r(t));
                Q=a*pagemtimes(Z(od,od,:),W');
                B=a*pagemtimes(pagemtimes(Z(ev,ev,:),W),Q);
                y=Z(ev,N+1,:);
                g=fn(y);
                b=fn(B);
                assert(all(b<1))
                e=fn(pagemtimes(B,y))./g./(1-b);
                h=fn(pagemtimes(Q,y))./g;
                j=fn(Q);
                lo=g.*hypot(max(0,1-e),max(0,h-j.*e));
                hi=g.*hypot(1+e,h+j.*e);
                nominal=G(:,t);
                frac=vecnorm(U(:,od,t),2,2)./nominal;
                assert(all(lo<=nominal*(1+1e-13)) && all(hi>=nominal*(1-1e-13)))
                out=[out;ratio method k d om r(t) max(b) max(e) max(h) max(frac) max(abs(nominal./g-1)) max(lo)*1e6 max(g)*1e6 max(nominal)*1e6 max(hi)*1e6];
            end
        end
    end
end
writeResults(folder,"gravity_bounds",["ratio","method","k","d","Omega","sector","B_F","even_bound","first_odd","odd_fraction","max_relative_change","lower","no_gravity","full","upper"],out)
end
