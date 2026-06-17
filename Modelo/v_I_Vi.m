function [v_IVi] = v_I_Vi(p_BVi,d_ci,V_IB,W_IB,W_CiCi,R_BCi,R_IB)
v_IVi=R_IB*(S(W_IB)*p_BVi+R_BCi*S(W_CiCi)*d_ci)+V_IB;
end

