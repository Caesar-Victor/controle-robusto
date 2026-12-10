function Kmat = pdc_ganhos()
%PDC_GANHOS Lê os ganhos PDC da variável celular K do workspace base
%   Kmat = pdc_ganhos() retorna uma matriz 16x4 cuja linha i é K{i}.
%   É chamada (extrinsic) pelo bloco Controlador PDC a cada período de
%   amostragem, de modo que alterar K no workspace durante a simulação
%   altera imediatamente a lei de controle u = sum_i h_i K{i} (x - xref).

r  = 16;
nx = 4;
try
    K = evalin('base', 'K');
catch
    error('PDC:semGanhos', ...
        'A variável K (célula 1x%d com K{i} de dimensão 1x%d) não existe no workspace base.', r, nx);
end
if ~iscell(K) || numel(K) ~= r
    error('PDC:ganhosInvalidos', ...
        'K deve ser uma célula com %d elementos (um ganho por regra).', r);
end
Kmat = zeros(r, nx);
for i = 1:r
    Ki = K{i};
    if numel(Ki) ~= nx
        error('PDC:ganhosInvalidos', 'K{%d} deve ter dimensão 1x%d.', i, nx);
    end
    Kmat(i,:) = reshape(Ki, 1, nx);
end
end
