%% Sintese LMI reproduzindo exatamente os 4 polos do artigo em theta = 0
yalmip('clear');

targetPoles = [-3.8535 + 3.5438i; -3.8535 - 3.5438i; ...
               -2.8004 + 0.8134i; -2.8004 - 0.8134i];

% place() resolve eig(A - B*K) = targetPoles; como u = +K*x, inverte-se o sinal
K_alvo = -place(A, B1, targetPoles);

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

% Projeta K_alvo na regiao viavel das LMIs do artigo
obj = norm(H1 - K_alvo*X, 'fro') + norm(H2 - K_alvo*X, 'fro');

opts = sdpsettings('solver','sedumi','verbose',0);
s = optimize(C, obj, opts);

Xv = value(X);
K1_polos = value(H1) / Xv;
K2_polos = value(H2) / Xv;

fprintf('Status LMI: problem = %d (%s)\n', s.problem, yalmiperror(s.problem));
disp('Polos obtidos em theta = 0 (alvo: -3.8535+-3.5438i e -2.8004+-0.8134i):');
disp(eig(A + B1*K1_polos));
disp('K1 (com polos exatos do artigo):');
disp(K1_polos);