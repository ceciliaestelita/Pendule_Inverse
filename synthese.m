%% ===================== PARTE 1: ESTUDO PRELIMINAR =====================
clear;
clc;
close all;

wnp = 6.2;                 
s= tf('s');             

%% 1.1: Função de transferência e estabilidade ---
Gp = 1 / (1 - s^2/wnp^2);  % Gp(s) = Y(s)/U(s)
disp('Função de transferência Gp(s):');
Gp 

% Forma alternativa explícita (equivalente): -wnp^2/(s^2 - wnp^2)
Gp2 = tf(-wnp^2, [1 0 -wnp^2]);

polos_Gp = pole(Gp);       % polos de Gp(s)
disp('Polos de Gp(s):');
disp(polos_Gp);

if all(real(polos_Gp) < 0)
    disp('Sistema ESTÁVEL em malha aberta.');
else
    disp(' Sistema INSTÁVEL em malha aberta (polo no semiplano direito).');
end

% Visualização dos polos e zeros
figure;
pzmap(Gp); grid on;
title('Mapa de polos e zeros de G_p(s)');

% Resposta ao degrau: mostra a divergência do sistema instável
figure;
step(Gp, 2); grid on;
title('Resposta ao degrau de G_p(s) (malha aberta)');

%% --- Questão 1.2: Representação de estado ---
% X = [y ; ydot]
A = [0      1;
    wnp^2  0];
B = [0;
    -wnp^2];
C = [1 0];
D = 0;

sys_ss = ss(A, B, C, D);
disp('Representação de estado:');
sys_ss

%% --- Verificação: ss -> tf ---
G_from_ss = tf(sys_ss);
disp('Função de transferência obtida a partir do espaço de estados:');
G_from_ss

% Comparação numérica com Gp (deve ser ~0)
erro_tf = norm(minreal(G_from_ss - Gp));
fprintf('Diferença entre as duas FT: %.2e\n', erro_tf);

%% --- Questão 1.3: Estabilidade via autovalores de A ---
autovalores = eig(A);
disp('Autovalores de A:');
disp(autovalores);

% Verificação: autovalores de A == polos de Gp(s)
% (ordena os dois vetores antes de comparar)
ok = norm(sort(autovalores) - sort(polos_Gp)) < 1e-9;
if ok
    disp('Verificação OK: autovalores de A = polos de Gp(s).');
else
    disp('ATENÇÃO: autovalores de A diferentes dos polos de Gp(s).');
end

if all(real(autovalores) < 0)
    disp('=> Sistema ESTÁVEL (representação de estado).');
else
    disp('=> Sistema INSTÁVEL (representação de estado).');
end

% Polinômio característico de A (deve ser [1 0 -wnp^2])
disp('Polinômio característico de A:');
disp(poly(A));

%% ===================== PARTE 2: RST =====================
wnp = 6.2;  Te = 0.2;

%% --- Q2.2: discretização ---
Gp  = tf(-wnp^2, [1 0 -wnp^2]);
Gz  = c2d(Gp, Te, 'zoh');                 % para conferir
a   = wnp*Te;  c = cosh(a);
A   = [1 -2*c 1];                         % polinômio em z^-1
B   = [0 (1-c) (1-c)];                    % (1-c)(z^-1 + z^-2)
disp('Gz (c2d):'); Gz
disp('Polos discretos de G(z):'); disp(roots([1 -2*c 1]));
fprintf('Ganho DC: %.4f\n', sum(B)/sum(A));

%% --- Q2.3: especificações e polos desejados ---
tr_esp = 2.5;
xi_des = 1;                               % sem ultrapassagem
w_des  = 2.2;                             % ajustado por simulação (4.75/tr = 1.9 é o ponto de partida)
Pc     = [1 2*xi_des*w_des w_des^2];      % Pc(s)
p_cont = roots(Pc);                       % polos contínuos
p_disc = exp(p_cont*Te);                  % polos discretos
p_aux  = [0.3 0.3];                       % polos auxiliares (rápidos)
P      = poly([p_disc.' p_aux]);          % P(z^-1) de grau 4
disp('Pc(s):'); disp(Pc);
disp('Polos contínuos:'); disp(p_cont);
disp('Polos discretos:'); disp(p_disc);
disp('P(z^-1):'); disp(P);

%% --- Q2.4: Bezout  A*S + B*R = P ---
% S = (1 - z^-1)(1 + s1p z^-1) = S0 + s1p*S1
S0 = [1 -1 0];   S1 = [0 1 -1];
AS0 = conv(A,S0);  AS1 = conv(A,S1);
Br0 = conv(B,[1 0 0]);  Br1 = conv(B,[0 1 0]);  Br2 = conv(B,[0 0 1]);
M   = [AS1.' Br0.' Br1.' Br2.'];          % 5x4 (linha 1 é trivial)
rhs = (P - AS0).';
x   = M(2:5,:) \ rhs(2:5);                % resolve as 4 equações
s1p = x(1);  R = x(2:4).';
S   = [1 s1p-1 -s1p];
T   = sum(P)/sum(B);                      % T = P(1)/B(1)
fprintf('s1p=%.4f | R=[%.4f %.4f %.4f] | T=%.4f\n', s1p, R, T);

% Verificação de Bezout
disp('Erro Bezout (deve ser ~0):');
disp(norm(conv(A,S) + conv(B,R) - P));

%% --- Q2.5: simulação com eventos em instantes diferentes ---
N  = 400;  t = (0:N-1)*Te;
yr = zeros(1,N); yr(6:end)   = 0.05;      % consigna em t = 1 s
py = zeros(1,N); py(101:end) = 0.01;      % perturbação de saída em t = 20 s
pu = zeros(1,N); pu(201:end) = 0.01;      % perturbação de entrada em t = 40 s

y = filter(B*T,P,yr) + filter(conv(S,B),P,pu) + filter(conv(A,S),P,py);
u = filter(A*T,P,yr) - filter(conv(B,R),P,pu) - filter(conv(A,R),P,py);

figure;
subplot(2,1,1); stairs(t,y,'LineWidth',1.5); hold on;
stairs(t,yr,'--r'); grid on; ylabel('y [m]');
legend('y','y_r'); title('RST: saída');
subplot(2,1,2); stairs(t,u,'LineWidth',1.5); hold on;
yline(0.3,'r--'); yline(-0.3,'r--'); grid on;
ylabel('u [m]'); xlabel('t [s]'); title('RST: comando (limites \pm0,3 m)');

% Métricas
yy = y(6:100)/0.05;
tr = (find(abs(yy-1)>0.05,1,'last'))*Te;
fprintf('tr5%% = %.2f s | ultrapassagem = %.2f %% | max|u| = %.3f m\n', ...
    tr, (max(yy)-1)*100, max(abs(u)));

%% ===================== PARTE 3: RETORNO DE ESTADO =====================
wnp = 6.2;  Te = 0.2;
A = [0 1; wnp^2 0];  B = [0; -wnp^2];  C = [1 0];  D = 0;

%% --- Q3.1: discretização, estabilidade, controlabilidade, observabilidade ---
sysd = c2d(ss(A,B,C,D), Te, 'zoh');
Ad = sysd.A;  Bd = sysd.B;  Cd = sysd.C;
disp('Ad ='); disp(Ad);  disp('Bd ='); disp(Bd);
disp('Autovalores de Ad:'); disp(eig(Ad));
disp('|autovalores| (>1 => instável):'); disp(abs(eig(Ad)));
fprintf('Posto de controlabilidade: %d (n=2)\n', rank(ctrb(Ad,Bd)));
fprintf('Posto de observabilidade : %d (n=2)\n', rank(obsv(Ad,Cd)));

%% --- Q3.2: ganhos com ação integral (sistema aumentado) ---
w_des = 1.9;
pd    = exp(-w_des*Te);                   % polo dominante discreto (duplo)
Aa = [Ad zeros(2,1); -Cd 1];
Ba = [Bd; 0];
p_ctrl = [pd pd 0.1];                     % 2 dominantes + 1 rápido
Kaug = acker(Aa, Ba, p_ctrl);             % u = -Kaug*[x; xi]
K  = Kaug(1:2);  Ki = Kaug(3);
disp('K, Ki ='); disp([K Ki]);
disp('Polos de malha fechada (controle):'); disp(eig(Aa-Ba*Kaug));

%% --- Q3.3: observador ---
p_obs = [0.1 0.1];
L = acker(Ad', Cd', p_obs)';
disp('L ='); disp(L);
disp('Polos do observador:'); disp(eig(Ad-L*Cd));

% Teste do observador (malha aberta, u = 0): o erro deve convergir a 0
N = 400;  t = (0:N-1)*Te;
x = [0.02; 0];  xh = [0; 0];
X = zeros(2,N);  Xh = zeros(2,N);
for k = 1:N
    X(:,k) = x;  Xh(:,k) = xh;
    yk = Cd*x;
    xh = Ad*xh + L*(yk - Cd*xh);
    x  = Ad*x;
    if abs(x(1)) > 1e3, break; end        % evita overflow (sistema instável)
end
kk = find(any(X~=0,1),1,'last'); kk = min(kk,40);
figure;
subplot(2,1,1); plot(t(1:kk),X(1,1:kk),t(1:kk),Xh(1,1:kk),'--'); grid on;
legend('y real','y estimado'); title('Observador: y');
subplot(2,1,2); plot(t(1:kk),X(2,1:kk),t(1:kk),Xh(2,1:kk),'--'); grid on;
legend('ydot real','ydot estimado'); title('Observador: ydot'); xlabel('t [s]');

%% --- Q3.2 e Q3.4: simulação (sem e com observador) ---
yr = zeros(1,N); yr(6:end)   = 0.05;
py = zeros(1,N); py(101:end) = 0.01;
pu = zeros(1,N); pu(201:end) = 0.01;

[y1,u1] = simula_retorno(false, Ad,Bd,Cd,K,Ki,L,yr,pu,py);   % sem observador
[y2,u2] = simula_retorno(true,  Ad,Bd,Cd,K,Ki,L,yr,pu,py);   % com observador

figure;
subplot(2,1,1); stairs(t,y1,'LineWidth',1.3); hold on;
stairs(t,y2,'--','LineWidth',1.3); stairs(t,yr,':r'); grid on;
legend('Estado medido','Com observador','y_r'); ylabel('y [m]');
title('Retorno de estado: saída');
subplot(2,1,2); stairs(t,u1,'LineWidth',1.3); hold on;
stairs(t,u2,'--','LineWidth',1.3);
yline(0.3,'r--'); yline(-0.3,'r--'); grid on;
ylabel('u [m]'); xlabel('t [s]'); title('Comando (limites \pm0,3 m)');

for m = 1:2
    if m==1, yy=y1; uu=u1; nome='Sem observador'; else, yy=y2; uu=u2; nome='Com observador'; end
    z  = yy(6:100)/0.05;
    tr = (find(abs(z-1)>0.05,1,'last'))*Te;
    fprintf('%s: tr5%%=%.2f s | ultrap.=%.2f %% | max|u|=%.3f m | y_final=%.4f\n', ...
        nome, tr, (max(z)-1)*100, max(abs(uu)), yy(end));
end

%% --- função local ---
function [y,u] = simula_retorno(usa_obs,Ad,Bd,Cd,K,Ki,L,yr,pu,py)
N = numel(yr);  y = zeros(1,N);  u = zeros(1,N);
x = [0;0];  xh = [0;0];  xi = 0;
for k = 1:N
    y(k) = Cd*x + py(k);                         % medida (com perturbação de saída)
    if usa_obs, xe = xh; else, xe = x; end       % estado usado na lei
    u(k) = -K*xe - Ki*xi;
    if usa_obs
        xh = Ad*xh + Bd*u(k) + L*(y(k) - Cd*xh); % observador
    end
    x  = Ad*x + Bd*(u(k) + pu(k));               % planta (perturbação de entrada)
    xi = xi + yr(k) - y(k);                      % integrador do erro
end
end
