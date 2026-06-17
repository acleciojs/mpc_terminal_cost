function [p,sigma,c_dc,c_da,c_dr,d_BF,d_CRB,d_CLB,d_WRB,d_WLB,d_A4VL,d_A5VL,S_F,S_C,S_W,S_V] = parametros_aerodinamicos()
d_BF = [-0.05345;0;-0.07182];
d_CRB = [0.250436;-0.259292;-0.097038];
d_CLB = [0.250436;0.259292;-0.097038];
d_WRB = [-0.331992;-0.360017;0.004812];
d_WLB = [-0.331992;0.360017;0.004812];
d_A4VL = [-0.1275;0;-0.2017];
d_A5VL = d_A4VL;
S_F = 0.1692;
S_C = 0.1075;
%S_C = 0.14;
S_W = 0.1457;
S_V = 0.1457;
c_dc = 1.211;
c_da = 1.211;
c_dr = 1.150;
sigma = deg2rad(5);
p  =1.29;
d = 1;
end

