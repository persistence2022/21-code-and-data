function [gain,q] = directLift(p,Omega,k,d,w,N)
m = 2*N+1;
idx = reshape(1:(7*m),7,m);
L = complex(zeros(7*m));
B = complex(zeros(7*m,3));
B(idx(1:3,N+1),:) = eye(3);
for h = 0:3
    angle = h*pi/2;
    [M,C,K] = rotorMatrices(p,Omega,k,d,angle);
    for l = 1:m
        v = w+(l-N-1)*Omega;
        H = (K+1i*v*C-v^2*M)/4;
        for j = max(1,l-1):min(m,l+1)
            L(idx(:,j),idx(:,l)) = L(idx(:,j),idx(:,l))+exp(-1i*(j-l)*angle)*H;
        end
    end
end
X = L\B;
q = X(reshape(idx(1:3,:),[],1),:);
F = exp(2i*pi/3*(0:2)'*[0,1,-1])/sqrt(3);
gain = [vecnorm(q*F),norm(q,2),norm(q(:,1)),norm(q(1:3:end,1))];
end
