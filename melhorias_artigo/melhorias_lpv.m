function varargout = melhorias_lpv(mode, u)
% MELHORIAS_LPV  Ponto de entrada.

if nargin == 0
    mode = 'run';
end

switch mode
    case 'run'
        melhorias_lpv_run();
    case 'ref'
        varargout{1} = melhorias_lpv_sys('ref', u);
    case 'plant'
        varargout{1} = melhorias_lpv_sys('plant', u);
    case 'ctrl'
        varargout{1} = melhorias_lpv_sys('ctrl', u(1:5), u(6:11), 'new');
    otherwise
        error('Modo invalido.');
end
end
