clear; clc;
yalmip('clear');

% 1. Parâmetros físicos
m = 8;
r = 0.019;
L = 0.75 / 2;
d = 0.037;
J0 = 0.015;
J_tot = J0 + m * d^2;

gamma = 0.2039;
alpha = 2;

% Convenção do controle
useNegativeFeedback = true;   % true => u = -Kx

% 2. Matriz de inércia nas rodas
m11 = (m * r^2) / 4 + (J_tot * r^2) / (4 * L^2);
m12 = (m * r^2) / 4 - (J_tot * r^2) / (4 * L^2);
M1 = [m11, m12;
      m12, m11];

calc_M2_inv = @(th) [ (r/2)*cos(th) + (d*r/(2*L))*sin(th), (r/2)*cos(th) - (d*r/(2*L))*sin(th);
                      (r/2)*sin(th) - (d*r/(2*L))*cos(th), (r/2)*sin(th) + (d*r/(2*L))*cos(th) ] / M1;

% 3. Sistema
F = [0, 1; -1, 0];
A = [-eye(2),       eye(2);
     F - eye(2), -F + eye(2)];

thetaV1 = 0;
thetaV2 = pi/3;   % ajuste para o vértice exato do artigo, se for diferente

B1 = [zeros(2,2); calc_M2_inv(thetaV1)];
B2 = [zeros(2,2); calc_M2_inv(thetaV2)];

Bw = [zeros(2,2); eye(2)];
Cz = [eye(2), zeros(2,2)];

% 4. Variáveis LMI
X  = sdpvar(4, 4, 'symmetric');
H1 = sdpvar(2, 4, 'full');
H2 = sdpvar(2, 4, 'full');

epsLMI = 1e-6;

Restricoes = [
    0.05 * eye(4) <= X <= 50 * eye(4), ...
    -500 <= H1 <= 500, ...
    -500 <= H2 <= 500, ...
    A*X + B1*H1 + (A*X + B1*H1)' + 2*alpha*X <= -epsLMI*eye(4), ...
    A*X + B2*H2 + (A*X + B2*H2)' + 2*alpha*X <= -epsLMI*eye(4), ...
    [A*X + B1*H1 + (A*X + B1*H1)',  Bw,           X*Cz';
     Bw',                          -gamma*eye(2), zeros(2,2);
     Cz*X,                          zeros(2,2),  -gamma*eye(2)] <= -epsLMI*eye(8), ...
    [A*X + B2*H2 + (A*X + B2*H2)',  Bw,           X*Cz';
     Bw',                          -gamma*eye(2), zeros(2,2);
     Cz*X,                          zeros(2,2),  -gamma*eye(2)] <= -epsLMI*eye(8)
];

opcoes = sdpsettings('solver', 'sedumi', 'verbose', 0);
sol = optimize(Restricoes, [], opcoes);

if sol.problem ~= 0
    disp('Status:');
    disp(sol.info);
else
    X_val = value(X);

    if useNegativeFeedback
        K1 = -value(H1) / X_val;
        K2 = -value(H2) / X_val;
    else
        K1 = value(H1) / X_val;
        K2 = value(H2) / X_val;
    end

    disp('--- K1 calculado ---'); disp(K1);
    disp('--- K2 calculado ---'); disp(K2);

    if useNegativeFeedback
        disp('--- Polos Vértice 1 ---'); disp(eig(A - B1*K1));
        disp('--- Polos Vértice 2 ---'); disp(eig(A - B2*K2));
    else
        disp('--- Polos Vértice 1 ---'); disp(eig(A + B1*K1));
        disp('--- Polos Vértice 2 ---'); disp(eig(A + B2*K2));
    end

    % 5. Ganho LPV global
    Ktheta = @(theta) (1 - theta/(2*pi)) * K1 + (theta/(2*pi)) * K2;

    % Exemplo de varredura do ganho
    thetaGrid = linspace(0, 2*pi, 200);
    Kgrid = zeros(2, 4, numel(thetaGrid));
    for k = 1:numel(thetaGrid)
        Kgrid(:,:,k) = Ktheta(thetaGrid(k));
    end

    % Exemplo: B(theta) exato do modelo
    Btheta = @(theta) [zeros(2,2); calc_M2_inv(theta)];

    % Exemplo de checagem de polos ao longo de theta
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
end
