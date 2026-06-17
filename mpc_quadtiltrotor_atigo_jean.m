clc
clear all
close all


addpath('./Modelo')
addpath('./Obstaculo')
if ispc
    disp('Voc� est� usando Windows.');
    addpath('C:\Users\samsu\Dropbox\Aclecio\codigos-modelos\MPC\casadi-3.6.5-windows64-matlab2018b')
elseif isunix
    disp('Voc� est� usando Linux ou um sistema Unix-like.');
    addpath('/home/aclecio/Dropbox/Aclecio/codigos-modelos/MPC/casadi-3.6.5-linux64-matlab2018b')
else
    disp('Sistema operacional n�o identificado.');
end


import casadi.*
amost = 0.01;%amostragem
N = 10; % Horizonte de Predi��o
%paraemtros simbolicos

%estados

estados = 30;
entradas = 8;
estados_a = 10;
U = SX.sym('U',entradas,N+1);
X = SX.sym('X',estados,N+1);
X0 = SX.sym('X0',estados);
X_r = SX.sym('X_r',estados);


J = 0;
% Inicialização da matriz Q 30x30 com zeros
Q = zeros(18, 18);

% Modificação dos elementos da diagonal da matriz Q para o valor 20
Q(1, 1) = 30;  % x
Q(2, 2) = 30;  % y
Q(3, 3) = 50;  % z
Q(4, 4) = 5;  % vbx
Q(5, 5) = 5;  % vby
Q(6, 6) = 5;  % vbz
Q(7, 7) = 5;  % p
Q(8, 8) = 5;  % q
Q(9, 9) = 5;  % r
Q(10, 10) = 5;  % w_alpha2
Q(11, 11) = 5;  % w_alpha3
Q(12, 12) = 5;  % w_alpha4
Q(13, 13) = 5;  % w_alpha5
Q(14, 14) = 20;  % phi_B
Q(15, 15) = 20;  % phi_a2
Q(16, 16) = 20;  % phi_a3
Q(17, 17) = 20;  % phi_a4
Q(18, 18) = 20;  % phi_a5


% Inicializaç09ão da matriz R 8x8 com zeros
R = zeros(8, 8);

% Modificação dos elementos da diagonal da matriz R para o valor 0.05

R(1, 1) = 0.01;  % f2
R(2, 2) = 0.01;  % f3
R(3, 3) = 0.01;  % f4
R(4, 4) = 0.01;  % f5
R(5, 5) = 0.1;  % tau2
R(6, 6) = 0.1;  % tau3
R(7, 7) = 0.1;  % tau4
R(8, 8) = 0.1;  % tau5



% Vetor dos estados de referencia

x_r(1) = 13;  % x
x_r(2) = 13;  % y
x_r(3) = 13;  % z

x_r(4) = 0;  % u
x_r(5) = 0;  % v
x_r(6) = 0;  % w

x_r(7) = 0;  % p
x_r(8) = 0;  % q
x_r(9) = 0;  % r

x_r(10) = 0; % w_alpha2
x_r(11) = 0; % w_alpha3
x_r(12) = 0; % w_alpha4
x_r(13) = 0; % w_alpha5

x_r(14) = deg2rad(0); % phi
x_r(15) = deg2rad(0); % theta
x_r(16) = deg2rad(0); % psi

x_r(17) = deg2rad(0); % alpha2
x_r(18) = deg2rad(0); % alpha3
x_r(19) = deg2rad(0); % alpha4
x_r(20) = deg2rad(0); % alpha5

x_r = Init(x_r);

g = [X(:,1)-X0];
k1 = 10;
k2 = 10;
%referncia



for k = 1:N
 %estados = [x,y,z,vx,vy,vz,p,q,r,omega2,omega3,omega4,omega5,phi_B,phi_a2,phi_a3,phi_a4,phi_a5;err_int];
 phi_B  = Attitude_error(X(14:22,k),X_r(14:22),k1,k2);
 phi_a2 = Attitude_error(X(23:24,k),X_r(23:24),k1,k2);
 phi_a3 = Attitude_error(X(25:26,k),X_r(25:26),k1,k2);
 phi_a4 = Attitude_error(X(27:28,k),X_r(27:28),k1,k2);
 phi_a5 = Attitude_error(X(29:30,k),X_r(29:30),k1,k2);

 x_ = [X(1:13,k)-X_r(1:13);phi_B;phi_a2;phi_a3;phi_a4;phi_a5];
 

 J = J+(x_)'*Q*(x_) +  U(:,k)'*R*U(:,k);

 g = [g;X(:,k+1)- simplify(IntegrationEuler(X(:,k),U(:,k),amost))];

end

K_e = diag([10,10,20,10,10,10,10,10]);
K_v = 20;
k = N+1;
 phi_B  = Attitude_error(X(14:22,k),X_r(14:22),k1,k2);
 phi_a2 = Attitude_error(X(23:24,k),X_r(23:24),k1,k2);
 phi_a3 = Attitude_error(X(25:26,k),X_r(25:26),k1,k2);
 phi_a4 = Attitude_error(X(27:28,k),X_r(27:28),k1,k2);
 phi_a5 = Attitude_error(X(29:30,k),X_r(29:30),k1,k2);
 x_e = [X(1:3,k)-X_r(1:3);phi_B;phi_a2;phi_a3;phi_a4;phi_a5];
 x_v = X(4:13,k)-X_r(4:13);
 vetor_R_IB = X(14:22,k);
vetor_R_a2 = X(23:24,k);
vetor_R_a3 = X(25:26,k);
vetor_R_a4 = X(27:28,k);
vetor_R_a5 = X(29:30,k);

%Conversao dos vetores para matrizes de rotacao

R_a2 = VetorToMatrix(vetor_R_a2);
R_a3 = VetorToMatrix(vetor_R_a3); 
R_a4 = VetorToMatrix(vetor_R_a4); 
R_a5 = VetorToMatrix(vetor_R_a5); 
beta = (5*pi)/180;
R_beta_25 = Rotacao(-beta,'x');
R_beta_34 = Rotacao(beta,'x');

R_IB = VetorToMatrix(vetor_R_IB);

R_C2 = R_a2*R_beta_25;
R_C3 = R_a3*R_beta_34; 
R_C4 = R_a4*R_beta_34; 
R_C5 = R_a5*R_beta_25; 
R = {R_IB,R_C2,R_C3,R_C4,R_C5};
M = Matriz_A(R);
Bn = Matriz_B(R);
fgn = vetor_fg(R)
Vf = 0.5*x_e'*K_e*x_e+0.5*K_v*x_v'*M*x_v; 
J = J+Vf;
ux = [1;0;0];
uy = [0;1;0];
R_a2ref = VetorToMatrix(X_r(23:24));
R_a3ref = VetorToMatrix(X_r(25:26));
R_a4ref = VetorToMatrix(X_r(27:28));
R_a5ref = VetorToMatrix(X_r(29:30));
dx_e = [x_v(1:3);-k1*ux'*reshape(X_r(14:22),3,3)'*R_IB*S(x_v(4:6))*ux-k2*uy'*reshape(X_r(14:22),3,3)'*R_IB*S(x_v(4:6))*uy;...
       -k1*ux'*R_a2ref'*R_a2*S(x_v(7)*uy)*ux-k2*uy'*R_a2ref'*R_a2*S(x_v(7)*uy)*uy;...
       -k1*ux'*R_a3ref'*R_a3*S(x_v(8)*uy)*ux-k2*uy'*R_a3ref'*R_a3*S(x_v(8)*uy)*uy;...
       -k1*ux'*R_a4ref'*R_a4*S(x_v(9)*uy)*ux-k2*uy'*R_a4ref'*R_a4*S(x_v(9)*uy)*uy;...
       -k1*ux'*R_a5ref'*R_a5*S(x_v(10)*uy)*ux-k2*uy'*R_a5ref'*R_a5*S(x_v(10)*uy)*uy];
fn = x_v'*Bn*U(:,k)+x_v'*fgn +x_e'*K_e*dx_e;
g = [g;fn];


opt_variables = [reshape(X,estados*(N+1),1);reshape(U,entradas*(N+1),1)];%trasnforma a matriz em uma unico vetor
P = [X0;X_r];
nlp_prob = struct('f',J,'x',opt_variables,'g',g,'p',P);
opts = struct;
opts.ipopt.max_iter = 2000;
opts.ipopt.print_level = 0;
opts.print_time = 0;
opts.ipopt.acceptable_tol = 10^-4;
opts.ipopt.acceptable_obj_change_tol = 10^-4;
solver = nlpsol('solver','ipopt',nlp_prob,opts);


args  =struct;
%maximo e minimo das entradas de controle

args.lbg(1:estados*(N+1)) = 0; % -1e-20 % Equality constraints
args.ubg(1:estados*(N+1)) = 0; % 1e-20 % Equality constraints

args.lbg(estados*(N+1):estados*(N+1)+1) = -inf; % -1e-20 % Equality constraints
args.ubg(estados*(N+1):estados*(N+1)+1) = 0; % 1e-20 % Equality constraints


args.lbx(1:estados:estados*(N+1),1) = -50;% lower bound of the states x
args.lbx(2:estados:estados*(N+1),1) = -50;% lower bound of the states  y
args.lbx(3:estados:estados*(N+1),1) = 0;% lower bound of the states z

args.lbx(4:estados:estados*(N+1),1) = -20;% lower bound of the states u
args.lbx(5:estados:estados*(N+1),1) = -20;% lower bound of the states  v
args.lbx(6:estados:estados*(N+1),1) = -20;% lower bound of the states w


args.lbx(7:estados:estados*(N+1),1) = -20;% lower bound of the states p
args.lbx(8:estados:estados*(N+1),1) = -20;% lower bound of the states  q
args.lbx(9:estados:estados*(N+1),1) = -20;% lower bound of the states r


args.lbx(10:estados:estados*(N+1),1) = -20;% lower bound of the states w_alpha2
args.lbx(11:estados:estados*(N+1),1) = -20;% lower bound of the states  w_alpha3
args.lbx(12:estados:estados*(N+1),1) = -20;% lower bound of the states w_alpah4
args.lbx(13:estados:estados*(N+1),1) = -20;% lower bound of the states w_alpha5



args.lbx(14:estados:estados*(N+1),1) = -inf;% lower bound of the states rb11
args.lbx(15:estados:estados*(N+1),1) = -inf;% lower bound of the states  rb12
args.lbx(16:estados:estados*(N+1),1) = -inf;% lower bound of the states rb33

args.lbx(17:estados:estados*(N+1),1) = -inf;% lower bound of the states  rb22
args.lbx(18:estados:estados*(N+1),1) = -inf;% lower bound of the states  rb22
args.lbx(19:estados:estados*(N+1),1) = -inf;% lower bound of the states rb23

args.lbx(20:estados:estados*(N+1),1) = -inf;% lower bound of the states rb31
args.lbx(21:estados:estados*(N+1),1) = -inf;% lower bound of the states  rb32
args.lbx(22:estados:estados*(N+1),1) = -inf;% lower bound of the states rb33

args.lbx(23:estados:estados*(N+1),1) = -inf;% lower bound of the states  ra2_12
args.lbx(24:estados:estados*(N+1),1) = -inf;% lower bound of the states ra2_13

args.lbx(25:estados:estados*(N+1),1) = -inf;% lower bound of the states  ra3_12
args.lbx(26:estados:estados*(N+1),1) = -inf;% lower bound of the states ra3_13

args.lbx(27:estados:estados*(N+1),1) = -inf;% lower bound of the states  ra4_12
args.lbx(28:estados:estados*(N+1),1) = -inf;% lower bound of the states ra4_13

args.lbx(29:estados:estados*(N+1),1) = -inf;% lower bound of the states  ra5_12
args.lbx(30:estados:estados*(N+1),1) = -inf;% lower bound of the states ra5_13

%entradas
args.lbx(estados*(N+1)+1:entradas:estados*(N+1)+entradas*(N+1),1) = 0;
args.lbx(estados*(N+1)+2:entradas:estados*(N+1)+entradas*(N+1),1) = 0;
args.lbx(estados*(N+1)+3:entradas:estados*(N+1)+entradas*(N+1),1) = 0;
args.lbx(estados*(N+1)+4:entradas:estados*(N+1)+entradas*(N+1),1) = 0;
args.lbx(estados*(N+1)+5:entradas:estados*(N+1)+entradas*(N+1),1) = -2;
args.lbx(estados*(N+1)+6:entradas:estados*(N+1)+entradas*(N+1),1) = -2;
args.lbx(estados*(N+1)+7:entradas:estados*(N+1)+entradas*(N+1),1) = -2;
args.lbx(estados*(N+1)+8:entradas:estados*(N+1)+entradas*(N+1),1) = -2;




args.ubx(1:estados:estados*(N+1),1) = 50;% upper bound of the states x
args.ubx(2:estados:estados*(N+1),1) = 50;% upper bound of the states  y
args.ubx(3:estados:estados*(N+1),1) = 50;% upper bound of the states z

args.ubx(4:estados:estados*(N+1),1) = 20;% upper bound of the states u
args.ubx(5:estados:estados*(N+1),1) = 20;% upper bound of the states  v
args.ubx(6:estados:estados*(N+1),1) = 20;% upper bound of the states w


args.ubx(7:estados:estados*(N+1),1) = 20;% upper bound of the states p
args.ubx(8:estados:estados*(N+1),1) = 20;% upper bound of the states  q
args.ubx(9:estados:estados*(N+1),1) = 20;% upper bound of the states r


args.ubx(10:estados:estados*(N+1),1) = 10;% upper bound of the states w_alpha2
args.ubx(11:estados:estados*(N+1),1) = 10;% upper bound of the states  w_alpha3
args.ubx(12:estados:estados*(N+1),1) = 10;% upper bound of the states w_alpah4
args.ubx(13:estados:estados*(N+1),1) = 10;% upper bound of the states w_alpha5



args.ubx(14:estados:estados*(N+1),1) = inf;% upper bound of the states rb11
args.ubx(15:estados:estados*(N+1),1) = inf;% upper bound of the states  rb12
args.ubx(16:estados:estados*(N+1),1) = inf;% upper bound of the states rb33

args.ubx(17:estados:estados*(N+1),1) = inf;% upper bound of the states  rb22
args.ubx(18:estados:estados*(N+1),1) = inf;% upper bound of the states  rb22
args.ubx(19:estados:estados*(N+1),1) = inf;% upper bound of the states rb23

args.ubx(20:estados:estados*(N+1),1) = inf;% upper bound of the states rb31
args.ubx(21:estados:estados*(N+1),1) = inf;% upper bound of the states  rb32
args.ubx(22:estados:estados*(N+1),1) = inf;% upper bound of the states rb33

args.ubx(23:estados:estados*(N+1),1) = inf;% upper bound of the states  ra2_12
args.ubx(24:estados:estados*(N+1),1) = inf;% upper bound of the states ra2_13

args.ubx(25:estados:estados*(N+1),1) = inf;% upper bound of the states  ra3_12
args.ubx(26:estados:estados*(N+1),1) = inf;% upper bound of the states ra3_13

args.ubx(27:estados:estados*(N+1),1) = inf;% upper bound of the states  ra4_12
args.ubx(28:estados:estados*(N+1),1) = inf;% upper bound of the states ra4_13

args.ubx(29:estados:estados*(N+1),1) = inf;% upper bound of the states  ra5_12
args.ubx(30:estados:estados*(N+1),1) = inf;% upper bound of the states ra5_13

%entradas
args.ubx(estados*(N+1)+1:entradas:estados*(N+1)+entradas*(N+1),1) = 80;
args.ubx(estados*(N+1)+2:entradas:estados*(N+1)+entradas*(N+1),1) = 80;
args.ubx(estados*(N+1)+3:entradas:estados*(N+1)+entradas*(N+1),1) = 80;
args.ubx(estados*(N+1)+4:entradas:estados*(N+1)+entradas*(N+1),1) = 80;
args.ubx(estados*(N+1)+5:entradas:estados*(N+1)+entradas*(N+1),1) = 2;
args.ubx(estados*(N+1)+6:entradas:estados*(N+1)+entradas*(N+1),1) = 2;
args.ubx(estados*(N+1)+7:entradas:estados*(N+1)+entradas*(N+1),1) = 2;
args.ubx(estados*(N+1)+8:entradas:estados*(N+1)+entradas*(N+1),1) = 2;

%parametros inciais
% Inicializando o vetor x0_init com zeros
x0_init(1) = 0.1;  % x
x0_init(2) = 0.1;  % y
x0_init(3) = 0.1;  % z
x0_init(4) = 0;  % u
x0_init(5) = 0;  % v
x0_init(6) = 0;  % w
x0_init(7) = 0;  % p
x0_init(8) = 0;  % q
x0_init(9) = 0;  % r

x0_init(10) = 0; % w_alpha2
x0_init(11) = 0; % w_alpha3
x0_init(12) = 0; % w_alpha4
x0_init(13) = 0; % w_alpha5

x0_init(14) = deg2rad(0); % phi
x0_init(15) = deg2rad(0); % theta
x0_init(16) = deg2rad(0); % psi

x0_init(17) = deg2rad(0); % alpha2
x0_init(18) = deg2rad(0); % alpha3
x0_init(19) = deg2rad(0); % alpha4
x0_init(20) = deg2rad(0); % alpha5

x0 = Init(x0_init);


u_0(1) = 80;  % f2
u_0(2) = 80;  % f3
u_0(3) = 80;  % f4
u_0(4) = 80;  % f5
u_0(5) = 0;  % tau2
u_0(6) = 0;  % tau3
u_0(7) = 0;  % tau4
u_0(8) = 0;  % tau5
u_0 = Equilibrio(x_r)
u_0 = repmat(u_0,1,N+1);

t_max = 40;
tolerancia = 0.5;

u_otimo = [];
x_otimo = [x0];

custo =[];
i = 0

 cont = 0;
for i = 1:25000
    
x_0 = repmat(x0, 1, N+1);
args.p = [x0; x_r];
args.x0 = [reshape(x_0, estados*(N+1), 1); reshape(u_0, entradas*(N+1), 1)];
sol = solver('x0', args.x0, 'lbx', args.lbx, 'ubx', args.ubx, 'lbg', args.lbg, 'ubg', args.ubg, 'p', args.p);
custo = [custo, full(sol.f)];
% Verificação do status da solução
if solver.stats.success
    cont = 0;
    memoria = full(sol.x);
    u_0 = reshape(memoria(estados*(N+1)+1:end),entradas,N+1); %transforma o vetor linha para o formato matricial de novo
    x_0_2 = reshape(memoria(1:estados*(N+1)),estados,N+1);
else
    disp('O solver não conseguiu otimizar.');
    cont = cont+1;
end
if(cont ==3)

   break;
end

u_otimo = [u_otimo,u_0(:,1)];
x_next = IntegrationEuler(x_0(:,1),u_0(:,1),amost);
x_otimo = [x_otimo,x_next];


disp('Estados:')
disp(x_otimo(:,end))
u_0 = [u_0(:,2:end),u_0(:,end)];
x0 = x_next;


 plot3(x_otimo(1,end),x_otimo(2,end),x_otimo(3,end),'*r')
 hold on
end
