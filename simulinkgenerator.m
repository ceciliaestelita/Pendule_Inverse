%% =====================================================================
%  gerar_modelos_simulink.m
%  Cria automaticamente dois modelos Simulink para o pendulo invertido:
%     1) pendulo_RST.slx              (regulador RST)
%     2) pendulo_retour_etat.slx      (retorno de estado + observador + integrador)
%  Requer: Simulink e Control System Toolbox (acker).
%  Uso: rode este script; ele calcula os ganhos, cria, salva e abre os modelos.
% =====================================================================
clear; clc; close all; bdclose all;

%% ------------------------ Parametros gerais -------------------------
wnp = 6.2;  Te = 0.2;
Tfin = 80;                         % tempo de simulacao [s]
amp_yr = 0.05;  t_yr = 1;          % consigna: degrau de 0.05 m em t = 1 s
amp_py = 0.01;  t_py = 20;         % perturbacao de saida em t = 20 s
amp_pu = 0.01;  t_pu = 40;         % perturbacao de entrada em t = 40 s
umax = 0.3;                        % limite do comando [m]

%% ------------------------ Projeto do RST ----------------------------
c  = cosh(wnp*Te);
A  = [1 -2*c 1];  B = [0 (1-c) (1-c)];
w_des = 2.2;  pd = exp(-w_des*Te);
P  = poly([pd pd 0.3 0.3]);
S0 = [1 -1 0];  S1 = [0 1 -1];
AS0 = conv(A,S0);  AS1 = conv(A,S1);
M   = [AS1.' conv(B,[1 0 0]).' conv(B,[0 1 0]).' conv(B,[0 0 1]).'];
rhs = (P - AS0).';
x   = M(2:5,:) \ rhs(2:5);
s1p = x(1);  R = x(2:4).';  S = [1 s1p-1 -s1p];
T   = sum(P)/sum(B);

%% ------------------- Projeto do retorno de estado -------------------
Ac = [0 1; wnp^2 0];  Bc = [0; -wnp^2];  Cc = [1 0];
sd = c2d(ss(Ac,Bc,Cc,0), Te, 'zoh');
Ad = sd.A;  Bd = sd.B;  Cd = sd.C;
Aa = [Ad zeros(2,1); -Cd 1];  Ba = [Bd; 0];
Kaug = acker(Aa, Ba, [pd pd 0.1]);
K = Kaug(1:2);  Ki = Kaug(3);
L = acker(Ad', Cd', [0.1 0.1])';

s = @(v) mat2str(v, 10);           % converte matriz em texto (parametros embutidos)

%% =====================================================================
%  MODELO 1: RST
% =====================================================================
m1 = 'pendulo_RST';
new_system(m1); open_system(m1);

addb(m1,'simulink/Sources/Step','yr',[30 40 70 70], ...
     'Time',num2str(t_yr),'Before','0','After',num2str(amp_yr),'SampleTime','0');
addb(m1,'simulink/Discrete/Discrete Transfer Fcn','T_sur_S',[130 35 250 75], ...
     'Numerator',s(T),'Denominator',s(S),'SampleTime',num2str(Te));
addb(m1,'simulink/Math Operations/Sum','somme_u',[300 55 320 95], ...
     'Inputs','+-','IconShape','round');
addb(m1,'simulink/Discontinuities/Saturation','sat_u',[360 55 400 95], ...
     'UpperLimit',num2str(umax),'LowerLimit',num2str(-umax));
addb(m1,'simulink/Math Operations/Sum','somme_pu',[450 65 470 105], ...
     'Inputs','++','IconShape','round');
addb(m1,'simulink/Sources/Step','pu',[390 140 430 170], ...
     'Time',num2str(t_pu),'Before','0','After',num2str(amp_pu),'SampleTime','0');
addb(m1,'simulink/Continuous/Transfer Fcn','Gp_s',[520 65 640 105], ...
     'Numerator',s(-wnp^2),'Denominator',s([1 0 -wnp^2]));
addb(m1,'simulink/Math Operations/Sum','somme_py',[690 70 710 110], ...
     'Inputs','++','IconShape','round');
addb(m1,'simulink/Sources/Step','py',[620 150 660 180], ...
     'Time',num2str(t_py),'Before','0','After',num2str(amp_py),'SampleTime','0');
addb(m1,'simulink/Discrete/Zero-Order Hold','CAN_ZOH',[600 230 650 260], ...
     'SampleTime',num2str(Te));
addb(m1,'simulink/Discrete/Discrete Transfer Fcn','R_sur_S',[380 225 500 265], ...
     'Numerator',s(R),'Denominator',s(S),'SampleTime',num2str(Te));
addb(m1,'simulink/Sinks/Scope','Scope',[800 55 840 135],'NumInputPorts','3');

lines1 = { 'yr/1','T_sur_S/1'
           'T_sur_S/1','somme_u/1'
           'somme_u/1','sat_u/1'
           'sat_u/1','somme_pu/1'
           'pu/1','somme_pu/2'
           'somme_pu/1','Gp_s/1'
           'Gp_s/1','somme_py/1'
           'py/1','somme_py/2'
           'somme_py/1','CAN_ZOH/1'
           'CAN_ZOH/1','R_sur_S/1'
           'R_sur_S/1','somme_u/2'
           'somme_py/1','Scope/1'
           'yr/1','Scope/2'
           'sat_u/1','Scope/3' };
for i = 1:size(lines1,1)
    add_line(m1, lines1{i,1}, lines1{i,2}, 'autorouting','on');
end
set_param(m1,'StopTime',num2str(Tfin),'Solver','ode45','MaxStep',num2str(Te/2));
save_system(m1);

%% =====================================================================
%  MODELO 2: Retorno de estado + observador + integrador
%  (chave manual: observador  x  estado real)
% =====================================================================
m2 = 'pendulo_retour_etat';
new_system(m2); open_system(m2);

addb(m2,'simulink/Sources/Step','yr',[20 40 60 70], ...
     'Time',num2str(t_yr),'Before','0','After',num2str(amp_yr),'SampleTime','0');
addb(m2,'simulink/Math Operations/Sum','somme_e',[110 45 130 85], ...
     'Inputs','+-','IconShape','round');
addb(m2,'simulink/Discrete/Discrete-Time Integrator','xi_integrateur',[170 45 220 85], ...
     'IntegratorMethod','Integration: Forward Euler', ...
     'SampleTime',num2str(Te),'gainval','1');
addb(m2,'simulink/Math Operations/Gain','Ki',[260 45 300 85],'Gain',s(Ki));
addb(m2,'simulink/Math Operations/Gain','K',[260 130 300 170], ...
     'Gain',s(K),'Multiplication','Matrix(K*u)');
addb(m2,'simulink/Signal Routing/Manual Switch','choix_etat',[200 130 235 170]);
addb(m2,'simulink/Math Operations/Sum','somme_u',[340 85 360 125], ...
     'Inputs','--','IconShape','round');
addb(m2,'simulink/Discontinuities/Saturation','sat_u',[400 85 440 125], ...
     'UpperLimit',num2str(umax),'LowerLimit',num2str(-umax));
addb(m2,'simulink/Math Operations/Sum','somme_pu',[490 95 510 135], ...
     'Inputs','++','IconShape','round');
addb(m2,'simulink/Sources/Step','pu',[430 190 470 220], ...
     'Time',num2str(t_pu),'Before','0','After',num2str(amp_pu),'SampleTime','0');
addb(m2,'simulink/Continuous/State-Space','Pendule_ss',[550 95 650 135], ...
     'A',s(Ac),'B',s(Bc),'C','eye(2)','D','zeros(2,1)','X0','[0;0]');
addb(m2,'simulink/Math Operations/Gain','C_sortie',[690 95 730 135], ...
     'Gain','[1 0]','Multiplication','Matrix(K*u)');
addb(m2,'simulink/Math Operations/Sum','somme_py',[770 100 790 140], ...
     'Inputs','++','IconShape','round');
addb(m2,'simulink/Sources/Step','py',[700 200 740 230], ...
     'Time',num2str(t_py),'Before','0','After',num2str(amp_py),'SampleTime','0');
addb(m2,'simulink/Discrete/Zero-Order Hold','CAN_y',[600 300 650 330], ...
     'SampleTime',num2str(Te));
addb(m2,'simulink/Discrete/Zero-Order Hold','CAN_x',[600 240 650 270], ...
     'SampleTime',num2str(Te));
addb(m2,'simulink/Signal Routing/Mux','mux_uy',[300 280 305 330],'Inputs','2');
addb(m2,'simulink/Discrete/Discrete State-Space','Observateur',[360 280 480 330], ...
     'A',s(Ad-L*Cd),'B',s([Bd L]),'C','eye(2)','D','zeros(2,2)', ...
     'X0','[0;0]','SampleTime',num2str(Te));
addb(m2,'simulink/Sinks/Scope','Scope',[870 90 910 170],'NumInputPorts','3');

lines2 = { 'yr/1','somme_e/1'
           'somme_e/1','xi_integrateur/1'
           'xi_integrateur/1','Ki/1'
           'Ki/1','somme_u/2'
           'Observateur/1','choix_etat/1'
           'CAN_x/1','choix_etat/2'
           'choix_etat/1','K/1'
           'K/1','somme_u/1'
           'somme_u/1','sat_u/1'
           'sat_u/1','somme_pu/1'
           'pu/1','somme_pu/2'
           'somme_pu/1','Pendule_ss/1'
           'Pendule_ss/1','C_sortie/1'
           'Pendule_ss/1','CAN_x/1'
           'C_sortie/1','somme_py/1'
           'py/1','somme_py/2'
           'somme_py/1','CAN_y/1'
           'CAN_y/1','somme_e/2'
           'sat_u/1','mux_uy/1'
           'CAN_y/1','mux_uy/2'
           'mux_uy/1','Observateur/1'
           'somme_py/1','Scope/1'
           'yr/1','Scope/2'
           'sat_u/1','Scope/3' };
% (a linha 'Observateur/1' -> 'choix_etat/1' usa a saida do observador)
for i = 1:size(lines2,1)
    add_line(m2, lines2{i,1}, lines2{i,2}, 'autorouting','on');
end
set_param(m2,'StopTime',num2str(Tfin),'Solver','ode45','MaxStep',num2str(Te/2));
save_system(m2);

fprintf('\nModelos criados: %s.slx e %s.slx\n', m1, m2);
fprintf('Dica: no modelo 2, de duplo clique na chave "choix_etat" para alternar\n');
fprintf('entre observador (entrada 1) e estado real (entrada 2).\n');

%% ------------------------- funcao local -----------------------------
function blk = addb(mdl, tipo, nome, pos, varargin)
    blk = [mdl '/' nome];
    add_block(tipo, blk, 'Position', pos, varargin{:});
end
