clear; clc;
yalmip('clear');

% ============================================================
% Parâmetros físicos
% ============================================================
m = 8;
r = 0.019;
L = 0.75 / 2;
d = 0.037;
J0 = 0.015;
% J_tot = J0 + m * d^2;

alpha = -2;
gamma = 0.2039;

useNegativeFeedback = false;   % u = -Kx

% ============================================================
% Modelo do artigo
% ============================================================
m11 = (m * r^2) / 4 + (J0 * r^2) / (4 * L^2);
m12 = (m * r^2) / 4 - (J0 * r^2) / (4 * L^2);
M1 = [m11, m12;
      m12, m11];

calc_M2_inv = @(th) [ (r/2)*cos(th) + (d*r/(2*L))*sin(th), (r/2)*cos(th) - (d*r/(2*L))*sin(th);
                      (r/2)*sin(th) - (d*r/(2*L))*cos(th), (r/2)*sin(th) + (d*r/(2*L))*cos(th) ] / M1;

F = [0, 1; -1, 0];
A = [-eye(2),       eye(2);
     F - eye(2), -F + eye(2)];

% Vértices do agendamento
% Ajuste estes pontos se o artigo usar outros dois vértices
thetaV1 = 0;
thetaV2 = 2*pi;

B1 = [zeros(2,2); calc_M2_inv(thetaV1)];
B2 = [zeros(2,2); calc_M2_inv(thetaV2)];

Bw = [zeros(2,2); eye(2)];
Cz = [eye(2), zeros(2,2)];

% ============================================================
% Síntese LMI
% ============================================================
X  = sdpvar(4, 4, 'symmetric');
H1 = sdpvar(2, 4, 'full');
H2 = sdpvar(2, 4, 'full');

epsLMI = 1e-7;

Restricoes = [
    X >= epsLMI * eye(4)

    A*X + B1*H1 + (A*X + B1*H1)' + 2*alpha*X <= -epsLMI*eye(4)
    A*X + B2*H2 + (A*X + B2*H2)' + 2*alpha*X <= -epsLMI*eye(4)

    [A*X + B1*H1 + (A*X + B1*H1)',  Bw,         X*Cz';
    Bw',                          -gamma*eye(2), zeros(2,2);
    Cz*X,                         zeros(2,2),   -gamma*eye(2)] <= -epsLMI*eye(8)

    [A*X + B2*H2 + (A*X + B2*H2)',  Bw,         X*Cz';
    Bw',                          -gamma*eye(2), zeros(2,2);
    Cz*X,                         zeros(2,2),   -gamma*eye(2)] <= -epsLMI*eye(8)

];

opcoes = sdpsettings('solver', 'sedumi', 'verbose', 1);
sol = optimize(Restricoes, [], opcoes);

if sol.problem ~= 0
    disp('Status:');
    disp(sol.info);
    error('A síntese LMI falhou.');
end

X_val = value(X);

if useNegativeFeedback
    K1 = -value(H1) / X_val;
    K2 = -value(H2) / X_val;
else
    K1 = value(H1) / X_val;
    K2 = value(H2) / X_val;
end

disp('--- K1 calculado ---');
disp(K1);

disp('--- K2 calculado ---');
disp(K2);

disp('cond(X) =');
disp(cond(X_val));

if useNegativeFeedback
    disp('--- Polos Vértice 1 ---');
    disp(eig(A - B1*K1));
    disp('--- Polos Vértice 2 ---');
    disp(eig(A - B2*K2));
else
    disp('--- Polos Vértice 1 ---');
    disp(eig(A + B1*K1));
    disp('--- Polos Vértice 2 ---');
    disp(eig(A + B2*K2));
end

% ============================================================
% Lei LPV convexa
% ============================================================
rho1 = @(theta) (thetaV2 - theta) ./ (thetaV2 - thetaV1);
rho2 = @(theta) (theta - thetaV1) ./ (thetaV2 - thetaV1);

sat01 = @(x) min(max(x, 0), 1);

Ktheta = @(theta) sat01(rho1(theta)) * K1 + sat01(rho2(theta)) * K2;
Btheta = @(theta) [zeros(2,2); calc_M2_inv(theta)];

% ============================================================
% Varredura dos polos ao longo de theta
% ============================================================
thetaGrid = linspace(0, 2*pi, 200);
polesGrid = zeros(4, numel(thetaGrid));

for k = 1:numel(thetaGrid)
    th = thetaGrid(k);
    Kt = Ktheta(th);
    Bt = Btheta(th);

    if useNegativeFeedback
        polesGrid(:,k) = eig(A - Bt*Kt);
    else
        polesGrid(:,k) = eig(A + Bt*Kt);
    end
end

figure;
plot(thetaGrid, real(polesGrid).', 'LineWidth', 1.2);
yline(-alpha, '--k', 'Re = -2');
grid on;
xlabel('\theta');
ylabel('Parte real dos polos');
title('Polos em malha fechada ao longo de \theta');

% ============================================================
% Simulação LPV básica com trajetória circular
% ============================================================
tspan = [0 20];
x0 = [0.10; -0.05; 0; 0];

thetaOfT = @(t) mod(atan2(cos(t), -sin(t)), 2*pi);

odefun = @(t, x) lpvClosedLoop(t, x, A, Btheta, Ktheta, thetaOfT, useNegativeFeedback);
[t, x] = ode45(odefun, tspan, x0);

% Referência circular
xD = cos(t);
yD = sin(t);

% Estados de erro: e = [x - xF; y - yF]
e = x(:,1:2);

% Reconstrução aproximada da trajetória real
xActual = xD - e(:,1);
yActual = yD - e(:,2);

figure;
plot(xD, yD, 'k--', 'LineWidth', 1.5); hold on;
plot(xActual, yActual, 'b', 'LineWidth', 1.5);
axis equal;
grid on;
xlabel('x');
ylabel('y');
legend('Referência', 'Trajetória real', 'Location', 'best');
title('Rastreamento da trajetória circular');

figure;
plot(t, x, 'LineWidth', 1.2);
grid on;
xlabel('t');
ylabel('Estados');
legend('x_1', 'x_2', 'x_3', 'x_4', 'Location', 'best');
title('Resposta em malha fechada LPV');

% ============================================================
% Função local
% ============================================================
function dx = lpvClosedLoop(t, x, A, Btheta, Ktheta, thetaOfT, useNegativeFeedback)
    theta = thetaOfT(t);
    B = Btheta(theta);
    K = Ktheta(theta);

    if useNegativeFeedback
        dx = (A - B*K) * x;
    else
        dx = (A + B*K) * x;
    end
end
