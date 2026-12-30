function traceAudit(folder)
A = readmatrix(fullfile(fileparts(fileparts(mfilename('fullpath'))),'input','archived_channels.csv'));
dt = 0.05;
time = A(:,1)*dt;
X = A(:,[2 3 5 7]);
[~,ix] = max(abs(X(:,1)-X(:,4)));
event = abs(1-X(ix,:)/X(ix,1))*100;
out = [];
for t = 0:10:100
    W = X(time>=t,:);
    [pk,j] = max(abs(W),[],1);
    rms0 = sqrt(mean(W.^2,1));
    sigma = std(W,0,1);
    for a=1:4
        out(end+1,:)=[t,a,size(W,1),pk(a),t+(j(a)-1)*dt,rms0(a),sigma(a),100*(1-pk(a)/pk(1)),100*(1-rms0(a)/rms0(1)),time(ix),event(a)];
    end
end
writeResults(folder,"archived_audit",["start","scheme","n","peak","peak_time","rms","sd","peak_drop_pct","rms_drop_pct","event_time","event_abs_pct"],out)
end
