clear; clc;

%% 1. Parametros e alvos do artigo
m  = 8;  r = 0.019;  L = 0.75/2;  d = 0.037;  J0 = 0.015;
alpha      = 2;
gammaPaper = 0.2039;

targetPoles = sort([-3.8535+3.5438i; -3.8535-3.5438i; ...
                    -2.8004+0.8134i; -2.8004-0.8134i]);
Kp1 = [ -13.8323,   10.4882,   -2.6317,    2.1816;
         -2.5738,  -21.7760,   -0.7221,   -4.0838];
targetNormK1 = norm(Kp1); % ~25.01

m11 = (m*r^2)/4 + (J0*r^2)/(4*L^2);
m12 = (m*r^2)/4 - (J0*r^2)/(4*L^2);
M1  = [m11 m12; m12 m11];

jr  = d*r/(2*L);
Jac = @(th) [ (r/2)*cos(th)+jr*sin(th), (r/2)*cos(th)-jr*sin(th);
              (r/2)*sin(th)-jr*cos(th), (r/2)*sin(th)+jr*cos(th) ];
Bfun = @(th) [zeros(2); Jac(th)/M1];

F = [0 1; -1 0];
A = [-eye(2),    eye(2);
      F-eye(2), -F+eye(2)];

B1 = Bfun(0);
B2 = Bfun(2*pi);
B_verts = {B1, B2};

%% 2. Loop 1: feasp (gamma fixo = 0.2039) variando raio R e escala de X
fprintf('=== LOOP 1: feasp (gamma = %.4f) variando R ===\n', gammaPaper);
fprintf('%-8s | %-10s | %-8s | %-10s | %s\n', 'R', 'tmin', '|K1|', 'ErroPolos', 'Polos (theta=0)');

Bw = [zeros(2); eye(2)];
Cz = [eye(2), zeros(2)];

R_list = [50, 100, 200, 350, 500, 800, 1200, 2000];
bestErr = inf;
bestRes = struct();

for R = R_list
    setlmis([]);
    X  = lmivar(1, [4 1]);
    H1 = lmivar(2, [2 4]);
    H2 = lmivar(2, [2 4]);
    
    for v = 1:2
        Bv = B_verts{v};
        Hv = (v==1)*H1 + (v==2)*H2;
        
        lp = newlmi;
        lmiterm([lp 1 1 X], A, 1, 's');
        lmiterm([lp 1 1 Hv], Bv, 1, 's');
        lmiterm([lp 1 1 X], 2*alpha, 1);
        
        lh = newlmi;
        lmiterm([lh 1 1 X], A, 1, 's');
        lmiterm([lh 1 1 Hv], Bv, 1, 's');
        lmiterm([lh 1 2 0], Bw);
        lmiterm([lh 1 3 X], 1, Cz');
        lmiterm([lh 2 2 0], -gammaPaper*eye(2));
        lmiterm([lh 3 3 0], -gammaPaper*eye(2));
    end
    
    lx = newlmi;
    lmiterm([-lx 1 1 X], 1, 1);
    lmiterm([lx 1 1 0], 1e-2*eye(4));
    
    lmisys = getlmis;
    [tmin, xfeas] = feasp(lmisys, [0, 0, R, 0, 1]); % silent
    
    if ~isempty(xfeas) && tmin < 0
        Xv = dec2mat(lmisys, xfeas, X);
        K1 = dec2mat(lmisys, xfeas, H1)/Xv;
        K2 = dec2mat(lmisys, xfeas, H2)/Xv;
        p  = sort(eig(A + B1*K1));
        errP = norm(p - targetPoles);
        
        fprintf('%-8d | %-10.5f | %-8.2f | %-10.3f | %s\n', ...
                R, tmin, norm(K1), errP, mat2str(p.', 3));
        
        if errP < bestErr
            bestErr = errP;
            bestRes = struct('metodo', sprintf('feasp R=%d', R), ...
                             'gamma', gammaPaper, 'K1', K1, 'K2', K2, 'polos', p);
        end
    end
end

%% 3. Loop 2: mincx com Bw = wb*I_4, Cz = I_4 (para bater em gamma ~ 0.2039)
fprintf('\n=== LOOP 2: mincx com Bw = wb*I_4, Cz = I_4 ===\n');
fprintf('%-8s | %-10s | %-8s | %-10s | %s\n', 'wb', 'gamma*', '|K1|', 'ErroPolos', 'Polos (theta=0)');

wb_list = [0.25, 0.28, 0.288, 0.30, 0.35];
for wb = wb_list
    Bw_t = wb * eye(4);
    Cz_t = eye(4);
    
    setlmis([]);
    X   = lmivar(1, [4 1]);
    H1  = lmivar(2, [2 4]);
    H2  = lmivar(2, [2 4]);
    gam = lmivar(1, [1 1]);
    
    for v = 1:2
        Bv = B_verts{v};
        Hv = (v==1)*H1 + (v==2)*H2;
        
        lp = newlmi;
        lmiterm([lp 1 1 X], A, 1, 's');
        lmiterm([lp 1 1 Hv], Bv, 1, 's');
        lmiterm([lp 1 1 X], 2*alpha, 1);
        
        lh = newlmi;
        lmiterm([lh 1 1 X], A, 1, 's');
        lmiterm([lh 1 1 Hv], Bv, 1, 's');
        lmiterm([lh 1 2 0], Bw_t);
        lmiterm([lh 1 3 X], 1, Cz_t');
        lmiterm([lh 2 2 gam], -1, eye(4));
        lmiterm([lh 3 3 gam], -1, eye(4));
    end
    
    lx = newlmi;
    lmiterm([-lx 1 1 X], 1, 1);
    lmiterm([lx 1 1 0], 1e-2*eye(4));
    
    lmisys = getlmis;
    c_obj = zeros(decnbr(lmisys), 1); c_obj(end) = 1;
    [g_opt, x_opt] = mincx(lmisys, c_obj, [1e-3, 100, 1e3, 10, 1]);
    
    if ~isempty(x_opt)
        Xv = dec2mat(lmisys, x_opt, X);
        K1 = dec2mat(lmisys, x_opt, H1)/Xv;
        K2 = dec2mat(lmisys, x_opt, H2)/Xv;
        p  = sort(eig(A + B1*K1));
        errP = norm(p - targetPoles);
        
        fprintf('%-8.3f | %-10.4f | %-8.2f | %-10.3f | %s\n', ...
                wb, g_opt, norm(K1), errP, mat2str(p.', 3));
        
        if errP < bestErr
            bestErr = errP;
            bestRes = struct('metodo', sprintf('mincx wb=%.3f', wb), ...
                             'gamma', g_opt, 'K1', K1, 'K2', K2, 'polos', p);
        end
    end
end

%% 4. Resumo do melhor candidato encontrado
fprintf('\n=== MELHOR CANDIDATO ENCONTRADO (%s) ===\n', bestRes.metodo);
fprintf('gamma = %.4f (artigo: %.4f) | Erro nos polos = %.3f\n', ...
        bestRes.gamma, gammaPaper, bestErr);
disp('K1:'); disp(bestRes.K1);
disp('K2:'); disp(bestRes.K2);
disp('Polos obtidos vs Alvo do artigo:');
disp([bestRes.polos, targetPoles]);