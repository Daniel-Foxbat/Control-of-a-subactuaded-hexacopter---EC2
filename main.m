% Add to path
addpath('Classes');
addpath('Conversions');

clear; 
clc; 
close all;

% Inputs da planta
sDrone.l = 0.5;            % Comprimento do braço [m]
sDrone.delta = pi/6;       % Ângulo dos rotores frontais [rad]
sDrone.k_f = 1e-5;         % Coeficiente de força/empuxo [N/(rad/s)^2]
sDrone.k = 0.01;           % Razão torque/empuxo (k_tau/k_f) [Nm/N]
sDrone.mu_m = 0.01;        % Constante de tempo do motor (\mu_m)
sDrone.k_m = 1000;         % Ganho do motor
sDrone.m = 1.0;            % Massa [kg]
sDrone.g = 9.81;           % Gravidade [m/s^2]
sDrone.J = 0.01 * eye(3);  % Matriz de Inércia [kg.m^2] 

% Parâmetros de simulação
Ts    = 0.001;        % Período de amostragem [s] 
Tend  = 30;           % Tempo de simulação [s]
f     = 0.1;          % Frequência do sinal de teste [Hz]

% Inputs do controlador          
sControl.K1 = diag([0.55, 0.55, 0.8]);     % Ganho proporcional, posição
sControl.K2 = diag([2.25, 2.25, 2.5]);     % Ganho derivativo, posição
sControl.K3 = diag([30, 30, 20]);    % Ganho proporcional, atitude
sControl.K4 = diag([20, 20, 10]);    % Ganho derivativo, atitude
sControl.m = 1.0;
sControl.l = 0.5; 
sControl.delta = pi/6; 
sControl.k_f = 1e-5;         % Coeficiente de força/empuxo [N/(rad/s)^2]
sControl.k = 0.01;           % Razão torque/empuxo (k_tau/k_f) [Nm/N]
sControl.mu_m = 0.01;        % Constante de tempo do motor (\mu_m)
sControl.k_m = 1000;
sControl.J = 0.01 * eye(3);  % Matriz de Inércia [kg.m^2] 
sControl.g = 9.81;           % Gravidade [m/s^2]
sControl.tau_max = [0.1; 0.1; 0.1]; % Adicionado limite de torque padrão
% sControl.r_ = r_;
% sControl.v_ = v_;

% Instanciação dos objetos
oDrone = cHexa(sDrone);
oControl = cControl(sControl);

% Preparação dos vetores de simulação
N = round(Tend / Ts);   
t = (0:N-1) * Ts;         

% Arrays de Log
R     = zeros(3, N);
R_    = zeros(3, N);
F_log = zeros(1, N);
TAU   = zeros(3, N);
ETA   = zeros(6, N);
EUL   = zeros(3, N);
EUL_  = zeros(3, N);
FG_   = zeros(3, N);

omg = 2 * pi * f;

% Laço principal de simulação
disp('Iniciando simulação...');
tic;

for k = 1:N
    tk = t(k);
    
    % Geração de referências
    psi_ = (pi/2) * (tk >= 0);
    
    r_ = [sin(omg * tk); 
          sin(omg * tk + pi/2); 
          0.1 * tk];
         
    v_ = [omg * cos(omg * tk); 
          omg * cos(omg * tk + pi/2); 
          0.1];
         
    a_ = [-omg^2 * sin(omg * tk); 
          -omg^2 * sin(omg * tk + pi/2); 
          0];

    % Alimentação do controle de posição e CCA
    oControl.r_ = r_;
    oControl.v_ = v_;
    oControl.a_ = a_;
    oControl.p_ = psi_;

    % Realimentação de estados (Planta -> Controlador)
    oControl.r = oDrone.r;
    oControl.v = oDrone.v;
    oControl.D = q2D(oDrone.q);
    oControl.w = oDrone.w;
    
    % Malha de controle (Dinâmica inversa)
    oControl = oControl.position_controler(); % Controlador de posição
    oControl = oControl.CCA(); % Cálculo de comando de atitude
    oControl = oControl.controle_de_atitude(); % Controle de atitude
    oControl = oControl.AC(); % Alocação de controle
   
    % Atualização de comando dos rotores (Controlador -> Planta)
    oDrone.eta = oControl.eta;

    % Planta
    oDrone = oDrone.propeller();
    oDrone = oDrone.efforts();
    oDrone = oDrone.dynamics();
    
    % Armazenamento de dados para os gráficos
    R(:, k)     = oDrone.r;
    R_(:, k)    = r_;
    F_log(k)    = oControl.f_;
    TAU(:, k)   = oControl.taub_;
    ETA(:, k)   = oDrone.eta;

      % Armazenamento de dados para os gráficos
    R(:, k)     = oDrone.r;
    R_(:, k)    = r_;
    F_log(k)    = oControl.f_;
    TAU(:, k)   = oControl.taub_;
    ETA(:, k)   = oDrone.eta;
    % n   = quat2eul(oDrone.q','XYZ');
    % EUL(:, k) = n;
    % [x,y,z] = dcm2angle(oControl.D_,'XYZ');
    % EUL_(:, k)  = [x,y,z]';
    % FG_(:, k)    = oControl.fg_;
end

tempo_simulacao = toc;
fprintf('Simulação concluída em %.4f segundos.\n', tempo_simulacao);

%% Geração dos gráficos
disp('Gerando gráficos...');

%%%%%%%%%%%%%%%%%%%%%%%%% PLOTS DE TESTE %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% figure;
% for i = 1:3
%     subplot(3,1,i)
%     hold on
%     plot(t,R(i,:)), plot(t,R_(i,:))
%     title("Deslocamento em x, y e z em relação ao comando")
% end
% 
% figure;
% plot(t, F_log);
% title("Força virtual")
% 
% figure;
% for i = 1:3
%     subplot(3,1,i)
%     hold on
%     plot(t,TAU(i,:))
%     title("Torque em x, y e z")
% end
% 
% figure;
% for i = 1:6
%     subplot(3,2,i)
%     hold on
%     plot(t,ETA(i,:))
%     title("ETAS advindos da alocação de controle")
% end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Configurações Globais de Qualidade (Estilo LaTeX)
set(0, 'DefaultTextInterpreter', 'latex');
set(0, 'DefaultLegendInterpreter', 'latex');
set(0, 'DefaultAxesTickLabelInterpreter', 'latex');

% Forçar cores padrão (Texto Preto, Fundo Branco)
set(0, 'DefaultFigureColor', 'w');
set(0, 'DefaultAxesColor', 'w');
set(0, 'DefaultTextColor', 'k');
set(0, 'DefaultAxesXColor', 'k');
set(0, 'DefaultAxesYColor', 'k');
set(0, 'DefaultAxesZColor', 'k');

% Definições de Cores das Linhas
azul    = [0, 0.4470, 0.7410];
laranja = [0.8500, 0.3250, 0.0980];
roxo    = [0.4940, 0.1840, 0.5560];

lw = 1.5;     % Espessura da linha
fs = 11;      % Tamanho da fonte
labels_xyz = {'x', 'y', 'z'};
labels_6dof = {'x', 'y', 'z', '\phi', '\theta', '\psi'};

% Figura 1: Deslocamento em x, y e z
fig1 = figure('Units', 'centimeters', 'Position', [2, 2, 16, 12], 'Color', 'w');
for i = 1:3
    ax = subplot(3, 1, i);
    hold on;
    p1 = plot(t, R(i,:), 'Color', azul, 'LineWidth', lw);
    p2 = plot(t, R_(i,:), 'Color', laranja, 'LineWidth', lw);
    
    ylabel(sprintf('Desloc. $%s$ (m)', labels_xyz{i}), 'FontSize', fs, 'Color', 'k');
    grid on;
    ax.FontSize = fs;
    ax.Box = 'on';
    ax.Color = 'w';
    ax.XColor = 'k';
    ax.YColor = 'k';
    
    if i == 1
        t_obj = title('Deslocamento em relac\~ao ao comando', 'FontSize', fs+2, 'Color', 'k');
        set(t_obj, 'Color', 'k'); % Redundância de segurança para o Modo Escuro
    end
    if i == 3
        xlabel('Tempo (s)', 'FontSize', fs, 'Color', 'k');
        legend([p1, p2], {'Real', 'Comando'}, 'Orientation', 'horizontal', 'Location', 'southoutside');
    end
end

% Figura 2: Força Virtual
fig2 = figure('Units', 'centimeters', 'Position', [4, 4, 12, 9], 'Color', 'w');
ax2 = axes;
plot(t, F_log, 'Color', azul, 'LineWidth', lw);
t_obj2 = title('For\c{c}a Virtual', 'FontSize', fs+2, 'Color', 'k');
set(t_obj2, 'Color', 'k');
xlabel('Tempo (s)', 'FontSize', fs, 'Color', 'k');
ylabel('For\c{c}a (N)', 'FontSize', fs, 'Color', 'k');
grid on;
ax2.FontSize = fs;
ax2.Box = 'on';
ax2.Color = 'w';
ax2.XColor = 'k';
ax2.YColor = 'k';

% Figura 3: Torques
fig3 = figure('Units', 'centimeters', 'Position', [6, 6, 16, 12], 'Color', 'w');
for i = 1:3
    ax = subplot(3, 1, i);
    plot(t, TAU(i,:), 'Color', roxo, 'LineWidth', lw);
    
    ylabel(sprintf('Torque $%s$ (N$\\cdot$m)', labels_xyz{i}), 'FontSize', fs, 'Color', 'k');
    grid on;
    ax.FontSize = fs;
    ax.Box = 'on';
    ax.Color = 'w';
    ax.XColor = 'k';
    ax.YColor = 'k';
    
    if i == 1
        t_obj3 = title('Torque em $x$, $y$ e $z$', 'FontSize', fs+2, 'Color', 'k');
        set(t_obj3, 'Color', 'k');
    end
    if i == 3
        xlabel('Tempo (s)', 'FontSize', fs, 'Color', 'k');
    end
end

% Figura 4: ETAs (Alocação de Controle)
fig4 = figure('Units', 'centimeters', 'Position', [8, 8, 18, 14], 'Color', 'w');
for i = 1:6
    ax = subplot(3, 2, i);
    plot(t, ETA(i,:), 'Color', azul, 'LineWidth', lw);
    
    % Agora o eixo Y mostra a escala numérica real dos dados de ETA(i,:)
    % E adicionamos um título individual claro para cada estado do vetor ETA
   t_obj_eta = title(sprintf('Estado $\\eta_{%d}$', i), 'FontSize', fs, 'Color', 'k', 'Interpreter', 'latex');
   set(t_obj_eta, 'Color', 'k');
    
    grid on;
    ax.FontSize = fs;
    ax.Box = 'on';
    ax.Color = 'w';
    ax.XColor = 'k';
    ax.YColor = 'k';
    
    % Rótulo lateral genérico apenas para indicar a unidade ou a variável se necessário
    ylabel(sprintf('$\\eta_{%d}$', i), 'FontSize', fs, 'Color', 'k', 'Interpreter', 'latex');
    
    if i == 5 || i == 6
        xlabel('Tempo (s)', 'FontSize', fs, 'Color', 'k');
    end
end
% Título geral da alocação de controle fixado no topo em preto
sgt = sgtitle('Estados $\eta$ advindos da alocac\~ao de controle', 'FontSize', fs+2, 'Interpreter', 'latex');
set(sgt, 'Color', 'k');

% --- SCRIPT DE EXPORTAÇÃO AUTOMÁTICA ---
% Remova o '%' das linhas abaixo para exportar as imagens com as correções aplicadas:
%
exportgraphics(fig1, 'deslocamentos.pdf', 'ContentType', 'vector', 'BackgroundColor', 'none');
exportgraphics(fig2, 'forca_virtual.pdf', 'ContentType', 'vector', 'BackgroundColor', 'none');
exportgraphics(fig3, 'torques.pdf', 'ContentType', 'vector', 'BackgroundColor', 'none');
exportgraphics(fig4, 'etas_alocacao.pdf', 'ContentType', 'vector', 'BackgroundColor', 'none');
