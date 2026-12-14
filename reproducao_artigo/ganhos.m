%% Sintese LMI convergindo para K1 ~ Kp1 e K2 ~ Kp2
yalmip('clear');
X  = sdpvar(4,4,'symmetric');
H1 = sdpvar(2,4,'full');
H2 = sdpvar(2,4,'full');

Acl1 = A*X + B1*H1;  He1 = Acl1 + Acl1';
Acl2 = A*X + B2*H2;  He2 = Acl2 + Acl2';

C = [X >= 1e-2*eye(4), X <= 1e4*eye(4), ...
     He1 + 2*alpha*X <= -1e-6*eye(4), ...
     He2 + 2*alpha*X <= -1e-6*eye(4), ...
     [He1, Bw, X*Cz'; Bw', -gammaPaper*eye(2), zeros(2); Cz*X, zeros(2), -gammaPaper*eye(2)] <= 0, ...
     [He2, Bw, X*Cz'; Bw', -gammaPaper*eye(2), zeros(2); Cz*X, zeros(2), -gammaPaper*eye(2)] <= 0];

% Funcao objetivo convexa: aproxima W1 = K1*X de Kp1*X e W2 = K2*X de Kp2*X
obj = norm(H1 - Kp1*X, 'fro') + norm(H2 - Kp2*X, 'fro');

opts = sdpsettings('solver','sedumi','verbose',0);
s = optimize(C, obj, opts);

Xv = value(X);
K1_rec = value(H1) / Xv;
K2_rec = value(H2) / Xv;

disp('K1 obtido (vs Kp1):'); disp(K1_rec);
disp('K2 obtido (vs Kp2):'); disp(K2_rec);