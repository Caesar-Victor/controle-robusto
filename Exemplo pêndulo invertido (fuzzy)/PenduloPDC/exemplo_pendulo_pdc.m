%% exemplo_pendulo_pdc.m
% Controle PDC do pêndulo invertido sobre carrinho com animação interativa.
%
%   - o carrinho segue o ponteiro do mouse (referência de posição);
%   - um clique aplica um pulso de força no carrinho, no sentido do ponto
%     clicado para o carrinho, com amplitude ajustável na animação;
%   - os ganhos são lidos da variável celular K a cada amostra, então é
%     possível trocar K no Command Window com a simulação rodando.
%
% Arquivos: pendulo_parametros.m, pendulo_ts.m, ts_pertinencias.m,
% pendulo_dinamica.m, pdc_ganhos.m, animacao_ponte.m,
% pendulo_animacao.html, criar_modelo_pendulo_pdc.m

clc
pasta = fileparts(mfilename('fullpath'));
addpath(pasta)

%% Parâmetros e modelo TS (16 regras)
pendulo_parametros
[A, B, etaLim] = pendulo_ts(par);

%% Verificação: o modelo TS reproduz o modelo não linear em Omega
rng(0)
erroTS = 0;
for k = 1:1000
    xt = [4*rand-2; 4*rand-2; thMax*(2*rand-1); wMax*(2*rand-1)];
    ut = 40*rand - 20;
    ht = ts_pertinencias(xt, par, etaLim);
    dxTS = zeros(4,1);
    for i = 1:numel(A)
        dxTS = dxTS + ht(i)*(A{i}*xt + B{i}*ut);
    end
    erroTS = max(erroTS, norm(dxTS - pendulo_dinamica(xt, ut, par), inf));
end
fprintf('Erro máximo entre o modelo TS e o não linear em Omega: %.1e\n', erroTS);
clear xt ut ht dxTS k i

%% Projeto dos ganhos PDC (Teorema 2)
% K deve ser uma célula 1x16 com K{i} de dimensão 1x4, na mesma ordem de
% A{i} e B{i}. A lei implementada é u = sum_i h_i(x) K{i} (x - xref).
%

out = controladorPDC(A,B,'decayRate',.76);

if out.feas == 1
    K = out.K;
end

if ~exist('K', 'var')
    error('Defina a célula K com os ganhos PDC antes de rodar a simulação.');
end

%% Diagrama Simulink e simulação em tempo real
mdl = 'pendulo_pdc';
if ~isfile(fullfile(pasta, [mdl '.slx']))
    criar_modelo_pendulo_pdc(mdl);
end
open_system(mdl)
set_param(mdl, 'SimulationCommand', 'start')
% Para parar: feche a janela da animação ou use o botão Stop do Simulink.
% Os sinais [xref, x(1:4), u, d] ficam em dados (estrutura com tempo).
