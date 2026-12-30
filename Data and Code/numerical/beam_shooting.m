function beam_shooting(work,stage)
arguments
    work (1,:) char
    stage (1,:) char {mustBeMember(stage,{'unit','pilot','run'})}
end
root=fileparts(mfilename('fullpath'));
work=char(java.io.File(work).getCanonicalPath());
assert(~startsWith(lower([work filesep]),lower([root filesep])));
out=fullfile(work,'shooting_results',stage);
if ~isfolder(out),mkdir(out);end
fprintf('MATLAB %s, %s\n',computer,stage);
if strcmp(stage,'unit')
    par=model([0;1],[1;1],[1;1],[0;1],[2 4]);
    q=solve(par,512);
    a=1.875104068711961;
    sigma=(cosh(a)+cos(a))/(sinh(a)+sin(a));
    val=cosh(a)-cos(a)-sigma*(sinh(a)-sin(a));
    dy=a*(sinh(a)+sin(a)-sigma*(cosh(a)-cos(a)))/val;
    keys={'angular frequency','modal weights','tip displacement','unit couple displacement',...
          'flexibility block','inertia entries','clamped and free ends','reciprocity'};
    err=[abs(q.omega-a^2);norm(q.B-[1;dy-1],inf);abs(q.tip-1/3);...
        abs(sum(q.R)-1/2);max(abs(q.K-[2 1;1 2]/6),[],'all');...
        abs(sum(q.J)-13/360);q.bc;q.reciprocity];
    writecsv(fullfile(out,'uniform.csv'),'identity,error',keys,err);
    fprintf('Uniform cantilever. Maximum absolute error %.7g\n',max(err));
    assert(all(err<1e-10));
    return
end
b=readtable(fullfile(root,'input','blade5.csv'),'VariableNamingRule','preserve');
c=jsondecode(fileread(fullfile(root,'config','study.json')));
stations=b.radius_m-b.radius_m(1);
guides=[0;1.3667;6.8333;30.75;47.15;55.35;57.4;61.5];
par=model(stations,b.edge_Nm2,c.model.scale5*b.mass_kgpm,guides,[4.5 7.5]);
assert(height(b)==49 && abs(trapz(stations,par.mu)-17608.780871068)<1e-7);
if strcmp(stage,'pilot'),divisions=[4 8];else,divisions=2.^(2:7);end
batch=cell(numel(divisions),1);
for j=1:numel(divisions)
    batch{j}=solve(par,divisions(j));
end
base=fullfile(work,'continuum_results','refined');
a=readtable(fullfile(base,'summary.csv'),'VariableNamingRule','preserve');
ref=(a.omega_rad_s_low+a.omega_rad_s_high)/2;
raw=readtable(fullfile(base,'coefficients.csv'),'VariableNamingRule','preserve','TextType','string');
names={'B','R','J','K'};
z=zeros(numel(divisions),11);
labels=cell(0,1);records=zeros(0,6);
assert(height(raw)==238);
for j=1:numel(divisions)
    r=batch{j};
    z(j,1:4)=[divisions(j),r.steps,r.omega,abs(r.omega-ref)/ref];
    for k=1:4
        s=raw(raw.parameter==names{k},:);
        exact=(s.value_low+s.value_high)/2;
        u=r.(names{k});
        if isvector(u),y=u(s.col+1);else,y=u(sub2ind(size(u),s.row+1,s.col+1));end
        delta=abs(y-exact);
        z(j,4+k)=max(delta)/max(abs(exact));
        labels=[labels;repmat(names(k),height(s),1)];
        records=[records;[repmat(divisions(j),height(s),1),s.row,s.col,y,exact,delta]];
    end
    z(j,9:11)=[r.bc,r.reciprocity,r.tip];
    fprintf('Steps %5d, omega %.11f, modal %.4g, cross %.4g, inertia %.4g, self %.4g\n',...
        z(j,2),z(j,3),z(j,5:8));
end
writecsv(fullfile(out,'levels.csv'),...
    'substeps,intervals,omega_rad_s,frequency_relative,modal_scaled,cross_scaled,moment_scaled,self_scaled,end_residual,reciprocity,tip_m_N',{},z);
writecsv(fullfile(out,'coefficients.csv'),...
    'parameter,substeps,row,col,shooting,reference_midpoint,absolute_error',labels,records);
if strcmp(stage,'run')
    assert(z(end,4)<5e-9 && z(end,5)<1e-7 && max(z(end,6:8))<5e-7);
    assert(max(z(end,9:10))<1e-9);
end
end

function writecsv(file,header,labels,v)
assert(size(v,2)>=1 && (isempty(labels) || numel(labels)==size(v,1)));
assert(numel(strsplit(header,','))==size(v,2)+double(~isempty(labels)));
assert(all(isfinite(v),'all'));
fid=fopen(file,'w','n','UTF-8');assert(fid>0);
cleanup=onCleanup(@()fclose(fid));
fprintf(fid,'%s\n',header);
for k=1:size(v,1)
    if ~isempty(labels),fprintf(fid,'%s,',labels{k});end
    fprintf(fid,'%.17g',v(k,1));
    if size(v,2)>1
        fprintf(fid,',%.17g',v(k,2:end));
    end
    fprintf(fid,'\n');
end
end

function p=model(x,ei,mu,guides,range)
assert(x(1)==0 && guides(1)==0 && x(end)==guides(end));
assert(all(diff(x)>0)&&all(diff(guides)>0)&&min(ei)>0&&min(mu)>0);
p.x=x;p.ei=ei;p.mu=mu;p.L=x(end);p.guides=guides;p.range=range;
end

function r=solve(p,sub)
edge=unique([p.x;p.guides]);
left=edge(1:end-1);len=diff(edge);
nodes=left+len.*((0:sub-1)/sub);
x=[reshape(nodes.',[],1);edge(end)];
t=x/p.L;
dx=diff(t);assert(min(dx)>0);
mid=(t(1:end-1)+t(2:end))/2;
points=[t(1:end-1),mid,t(2:end)];
g=interp1(p.x/p.L,p.ei/p.ei(1),points,'linear');
m=interp1(p.x/p.L,p.mu/p.mu(1),points,'linear');
gamma=p.mu(1)*p.L^4/p.ei(1);
opt=optimset('TolX',1e-13,'Display','off');
om=fzero(@(w)shoot(w,dx,g,m,gamma),p.range,opt);
[~,Y,H]=shoot(om,dx,g,m,gamma);
[~,~,U]=svd(Y(3:4,:));
q=U(:,end);u=reshape(reshape(permute(H,[1 3 2]),[],2)*q,4,[]);
u=u/u(1,end);
r.bc=max(abs([u(1:2,1);u(3:4,end)]));
[ok,ix]=ismember(p.guides,x);assert(all(ok));
phi=u(1,ix).';slope=u(2,ix).'/p.L;
avg=diff(phi)./diff(p.guides);
r.B=reshape([avg-slope(1:end-1),slope(2:end)-avg].',[],1);
r.steps=numel(dx);r.omega=om;
[r.K,r.R,r.J,r.tip,r.reciprocity]=staticarms(t,points,g,m,p);
end

function [d,w,hist]=shoot(w0,h,A,rho,c)
p=c*w0*w0;
w=[zeros(2,2);eye(2)];
if nargout>2,hist=zeros(4,2,numel(h)+1);hist(:,:,1)=w;end
for k=1:numel(h)
    a=h(k)*0.5;
    k1=state(w,A(k,1),p*rho(k,1));
    k2=state(w+a*k1,A(k,2),p*rho(k,2));
    k3=state(w+a*k2,A(k,2),p*rho(k,2));
    k4=state(w+h(k)*k3,A(k,3),p*rho(k,3));
    w=w+h(k)/6*(k1+2*k2+2*k3+k4);
    if nargout>2,hist(:,:,k+1)=w;end
end
d=det(w(3:4,:));
end

function d=state(w,a,b)
d=[w(2,:);w(3,:)/a;w(4,:);b*w(1,:)];
end

function [K,R,J,tip,err]=staticarms(t,points,A,rho,p)
x=p.guides/p.L;L=p.L;EI=p.ei(1);
n=2*(numel(x)-1);
w=zeros(n+1,1);s=w;
K=zeros(n);R=zeros(n,1);J=R;
for k=1:size(points,1)
    sgrid=points(k,:);h=t(k+1)-t(k);
    j=find(x<sgrid(2),1,'last');
    N=zeros(n,3);
    N((2*j-1):2*j,:)=[x(j+1)-sgrid;sgrid-x(j)]/(x(j+1)-x(j));
    tiparm=1-sgrid;
    curve=[tiparm;N]./A(k,:);
    s2=s+0.5*h*curve(:,1);
    s3=s+0.5*h*curve(:,2);
    s4=s+h*curve(:,2);
    w2=w+0.5*h*s;
    w3=w+0.5*h*s2;
    w4=w+h*s3;
    local=[w,w2,w3,w4];
    wt=h/6*[1,2,2,1].*rho(k,[1,2,2,3]);
    J=J+local(2:end,:)*(wt.*local(1,:)).';
    w=w+h/6*(s+2*s2+2*s3+s4);
    s=s+h/6*(curve(:,1)+4*curve(:,2)+curve(:,3));
    kernel=N.*(h/6*[1,4,1]./A(k,:));
    R=R+kernel*tiparm.';
    K=K+kernel*N.';
end
err=max(abs(R-w(2:end)))/max(abs(R));
R=R*L^2/EI;
K=K*L/EI;
J=J*p.mu(1)*L^6/EI^2;
tip=w(1)*L^3/EI;
end
