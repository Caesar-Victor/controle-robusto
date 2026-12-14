clear; clc;

%% 1. Parametros da Tabela 1 do artigo
m  = 8;  r = 0.019;  L = 0.75/2;  d = 0.037;
J0 = 0.015;
alpha      = 2;
gammaPaper = 0.2039;
thetaV1    = 0;
thetaV2    = 2*pi;

m11 = (m*r^2)/4 + (J0*r^2)/(4*L^2);
m12 = (m*r^2)/4 - (J0*r^2)/(4*L^2);
M1  = [m11 m12; m12 m11];

jr  = d*r/(2*L);
Jac = @(th) [ (r/2)*cos(th)+jr*sin(th), (r/2)*cos(th)-jr*sin(th);
              (r/2)*sin(th)-jr*cos(th), (r/2)*sin(th)+jr*cos(th) ];
Bfun = @(th) [zeros(2); Jac(th)/M1];

% dtheta = 1 -> dJ*inv(J) = -F
F = [0 1; -1 0];
A = [-eye(2),    eye(2);
      F-eye(2), -F+eye(2)];

B1 = Bfun(thetaV1);
B2 = Bfun(thetaV2);
Bw = [zeros(2); eye(2)];
Cz = [eye(2), zeros(2)];

%% 2. Formulacao das LMIs (Eq. 27 do artigo) via Robust Control Toolbox
setlmis([]);
X  = lmivar(1, [4 1]);   % Matriz simetrica 4x4
H1 = lmivar(2, [2 4]);   % W1 = K1 * X
H2 = lmivar(2, [2 4]);   % W2 = K2 * X

B_verts = {B1, B2};
H_verts = {H1, H2};

for v = 1:2
    Bv = B_verts{v};
    Hv = H_verts{v};
    
    % LMI de alocacao de polos: (A*X + Bv*Hv) + (A*X + Bv*Hv)' + 2*alpha*X < 0
    lmi_p = newlmi;
    lmiterm([lmi_p 1 1 X], A, 1, 's');
    lmiterm([lmi_p 1 1 Hv], Bv, 1, 's');
    lmiterm([lmi_p 1 1 X], 2*alpha, 1);
    
    % LMI do Bounded Real Lemma (Eq. 26 do artigo)
    lmi_h = newlmi;
    lmiterm([lmi_h 1 1 X], A, 1, 's');
    lmiterm([lmi_h 1 1 Hv], Bv, 1, 's');
    lmiterm([lmi_h 1 2 0], Bw);
    lmiterm([lmi_h 1 3 X], 1, Cz');
    lmiterm([lmi_h 2 2 0], -gammaPaper*eye(2));
    lmiterm([lmi_h 3 3 0], -gammaPaper*eye(2));
end

% Condicao X > 0 (com piso minimo para evitar divisao por zero em H/X)
lmi_xmin = newlmi;
lmiterm([-lmi_xmin 1 1 X], 1, 1);
lmiterm([lmi_xmin 1 1 0], 1e-2*eye(4));

lmisys = getlmis;

%% 3. Resolucao com 'feasp' (conforme indicado na Secao 3 do artigo)
% options(5) = 1 silencia o log; options(2) limita o raio de busca R
options = [0, 0, 500, 0, 0]; 
[tmin, xfeas] = feasp(lmisys, options);

Xv = dec2mat(lmisys, xfeas, X);
K1 = dec2mat(lmisys, xfeas, H1) / Xv;
K2 = dec2mat(lmisys, xfeas, H2) / Xv;

fprintf('\ntmin = %.6f (< 0 => viavel)\n', tmin);
disp('K1 reproduzido:'); disp(K1);
disp('K2 reproduzido:'); disp(K2);

%% 4. Verificacao dos polos nos vertices (comparacao com a Secao 4 do artigo)
fprintf('Polos em theta = 0 (com K1):\n');
disp(eig(A + B1*K1));

fprintf('Polos em theta = 2*pi (com K2):\n');
disp(eig(A + B2*K2));

%% 5. Conferencia com os valores exatos publicados no artigo
Kp1 = [ -13.8323,   10.4882,   -2.6317,    2.1816;
         -2.5738,  -21.7760,   -0.7221,   -4.0838];
Kp2 = [-611.7131,  604.7814, -160.4825,  209.8870;
       -439.3098, -705.9272, -156.5334, -217.6792];

fprintf('Polos do artigo em theta = 0 (Kp1):\n');
disp(eig(A + B1*Kp1));

fprintf('Polos do artigo em theta = 2*pi (Kp2):\n');
disp(eig(A + B2*Kp2));