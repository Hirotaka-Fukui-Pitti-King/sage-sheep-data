# Task III: literal stationary equilibrium in research/redesign/model-final.qmd.
# K_j[0] and B[0] denote next-period stationary stocks; production uses [-1].
# All flow units are divided by S_t; p_T=1. B and net trade are signed.
using MacroModelling

@model FinalSOE begin
    z_A[0] = rho_A*z_A[-1] + sigma_A*eps_A[x]
    z_T[0] = rho_T*z_T[-1] + sigma_T*eps_T[x]
    lp_M[0] = rho_M*lp_M[-1] + L11*eps_M[x]
    lp_X[0] = rho_X*lp_X[-1] + L21*eps_M[x] + L22*eps_X[x]
    p_M[0] = exp(lp_M[0])
    p_X[0] = exp(lp_X[0])
    P_F[0] = (omega_M*p_M[0]^(1-sigma_F) + (1-omega_M)*p_D[0]^(1-sigma_F))^(1/(1-sigma_F))
    P_C[0] = P_F[0]^alpha_F
    P_H[0] = P_F[0]^eta
    s_M[0] = omega_M*(p_M[0]/P_F[0])^(1-sigma_F)
    s_D[0] = 1-s_M[0]
    lambda[0] = 1/(P_C[0]*C[0])
    C_F[0] = alpha_F*P_C[0]*C[0]/P_F[0]
    C_M[0] = s_M[0]*alpha_F*P_C[0]*C[0]/p_M[0]
    C_D[0] = s_D[0]*alpha_F*P_C[0]*C[0]/p_D[0]
    C_T[0] = (1-alpha_F)*P_C[0]*C[0]

    q_M[0] = A_M*exp(z_A[0])*K_M[-1]^alpha*N_M[0]^(1-alpha)*(mu*p_M[0]/P_H[0])^(mu/(1-mu))
    V_M[0] = (1-mu)*p_M[0]*q_M[0]
    w_M[0] = (1-alpha)*V_M[0]/N_M[0]
    r_M[0] = alpha*V_M[0]/K_M[-1]
    chi*N_M[0]^varphi = lambda[0]*w_M[0]
    a_M[0] = G_growth*K_M[0]/K_M[-1]
    I_M[0] = G_growth*K_M[0]-(1-delta)*K_M[-1]
    adj_M[0] = phi_K/2*(a_M[0]-G_growth)^2*K_M[-1]
    lambda[0]*(1+phi_K*(a_M[0]-G_growth)) = beta/g*lambda[1]*(r_M[1]+1-delta+phi_K/2*(a_M[1]^2-G_growth^2))
    H_M[0] = mu*p_M[0]*q_M[0]/P_H[0]
    HF_M[0] = eta*mu*p_M[0]*q_M[0]/P_F[0]
    HM_M[0] = s_M[0]*eta*mu*p_M[0]*q_M[0]/p_M[0]
    HD_M[0] = s_D[0]*eta*mu*p_M[0]*q_M[0]/p_D[0]
    HT_M[0] = (1-eta)*mu*p_M[0]*q_M[0]

    q_D[0] = A_D*exp(z_A[0])*K_D[-1]^alpha*N_D[0]^(1-alpha)*(mu*p_D[0]/P_H[0])^(mu/(1-mu))
    V_D[0] = (1-mu)*p_D[0]*q_D[0]
    w_D[0] = (1-alpha)*V_D[0]/N_D[0]
    r_D[0] = alpha*V_D[0]/K_D[-1]
    chi*N_D[0]^varphi = lambda[0]*w_D[0]
    a_D[0] = G_growth*K_D[0]/K_D[-1]
    I_D[0] = G_growth*K_D[0]-(1-delta)*K_D[-1]
    adj_D[0] = phi_K/2*(a_D[0]-G_growth)^2*K_D[-1]
    lambda[0]*(1+phi_K*(a_D[0]-G_growth)) = beta/g*lambda[1]*(r_D[1]+1-delta+phi_K/2*(a_D[1]^2-G_growth^2))
    H_D[0] = mu*p_D[0]*q_D[0]/P_H[0]
    HF_D[0] = eta*mu*p_D[0]*q_D[0]/P_F[0]
    HM_D[0] = s_M[0]*eta*mu*p_D[0]*q_D[0]/p_M[0]
    HD_D[0] = s_D[0]*eta*mu*p_D[0]*q_D[0]/p_D[0]
    HT_D[0] = (1-eta)*mu*p_D[0]*q_D[0]

    q_X[0] = A_X*exp(z_A[0])*K_X[-1]^alpha*N_X[0]^(1-alpha)*(mu*p_X[0]/P_H[0])^(mu/(1-mu))
    V_X[0] = (1-mu)*p_X[0]*q_X[0]
    w_X[0] = (1-alpha)*V_X[0]/N_X[0]
    r_X[0] = alpha*V_X[0]/K_X[-1]
    chi*N_X[0]^varphi = lambda[0]*w_X[0]
    a_X[0] = G_growth*K_X[0]/K_X[-1]
    I_X[0] = G_growth*K_X[0]-(1-delta)*K_X[-1]
    adj_X[0] = phi_K/2*(a_X[0]-G_growth)^2*K_X[-1]
    lambda[0]*(1+phi_K*(a_X[0]-G_growth)) = beta/g*lambda[1]*(r_X[1]+1-delta+phi_K/2*(a_X[1]^2-G_growth^2))
    H_X[0] = mu*p_X[0]*q_X[0]/P_H[0]
    HF_X[0] = eta*mu*p_X[0]*q_X[0]/P_F[0]
    HM_X[0] = s_M[0]*eta*mu*p_X[0]*q_X[0]/p_M[0]
    HD_X[0] = s_D[0]*eta*mu*p_X[0]*q_X[0]/p_D[0]
    HT_X[0] = (1-eta)*mu*p_X[0]*q_X[0]

    q_T[0] = A_T*exp(z_T[0])*K_T[-1]^alpha*N_T[0]^(1-alpha)
    V_T[0] = q_T[0]
    w_T[0] = (1-alpha)*V_T[0]/N_T[0]
    r_T[0] = alpha*V_T[0]/K_T[-1]
    chi*N_T[0]^varphi = lambda[0]*w_T[0]
    a_T[0] = G_growth*K_T[0]/K_T[-1]
    I_T[0] = G_growth*K_T[0]-(1-delta)*K_T[-1]
    adj_T[0] = phi_K/2*(a_T[0]-G_growth)^2*K_T[-1]
    lambda[0]*(1+phi_K*(a_T[0]-G_growth)) = beta/g*lambda[1]*(r_T[1]+1-delta+phi_K/2*(a_T[1]^2-G_growth^2))

    lambda[0]*(1-phi_B*G_growth*(B[0]-Bbar)) = beta/g*R*lambda[1]
    B_in[0] = B[-1]
    adj_B[0] = phi_B*G_growth^2/2*(B[0]-Bbar)^2
    I[0] = I_M[0] + I_D[0] + I_X[0] + I_T[0]
    adj_K[0] = adj_M[0] + adj_D[0] + adj_X[0] + adj_T[0]
    N[0] = N_M[0] + N_D[0] + N_X[0] + N_T[0]
    K_total[0] = K_M[-1]+K_D[-1]+K_X[-1]+K_T[-1]
    GDP_nom[0] = V_M[0] + V_D[0] + V_X[0] + V_T[0]
    P_C[0]*C[0]+I[0]+adj_K[0]+adj_B[0]+Gbar+R*B[-1] = GDP_nom[0]+G_growth*B[0]
    q_D[0] = C_D[0]+HD_M[0] + HD_D[0] + HD_X[0]
    M_net[0] = C_M[0]+HM_M[0] + HM_D[0] + HM_X[0]-q_M[0]
    X_net[0] = q_X[0]
    NX_T[0] = q_T[0]-C_T[0]-I[0]-adj_K[0]-adj_B[0]-Gbar-(HT_M[0] + HT_D[0] + HT_X[0])
    TB[0] = p_X[0]*X_net[0]-p_M[0]*M_net[0]+NX_T[0]
    GDP_real[0] = q_M[0] + q_D[0] + q_X[0] + q_T[0]-(HM_M[0] + HM_D[0] + HM_X[0])-(HD_M[0] + HD_D[0] + HD_X[0])-(HT_M[0] + HT_D[0] + HT_X[0])
    F_intermediate[0] = HF_M[0] + HF_D[0] + HF_X[0]
    d_abs[0] = p_M[0]*M_net[0]/(P_F[0]*(C_F[0]+F_intermediate[0]))
    TOT[0] = p_X[0]/p_M[0]
    g_y[0] = log(GDP_real[0])-log(GDP_real[-1])
    g_c[0] = log(C[0])-log(C[-1])
    g_M[0] = lp_M[0]-lp_M[-1]
    g_X[0] = lp_X[0]-lp_X[-1]
    g_y_raw[0] = log(g)+g_y[0]
    g_c_raw[0] = log(g)+g_c[0]
end;

# BFA default from the executed Task II-D output, replaced by each country row.
@parameters FinalSOE guess = Dict(:C => 0.620104, :p_D => 1.0, :K_M => 0.161052, :K_D => 0.161052, :K_X => 0.001323, :K_T => 1.442120, :N_M => 0.039347, :N_D => 0.039347, :N_X => 0.003566, :N_T => 0.117741, :B => 0.306184) begin
    R = 1.11
    g = 1.02406067435251
    G_growth = 1.05241110500752
    beta = 0.922577184101359
    alpha = 0.289544493813792
    mu = 0.41
    eta = 0.56
    alpha_F = 0.418849136273403
    delta = 0.0539969841816595
    Bbar = 0.306183645046986
    Gbar = 0.174394646720982
    omega_M = 0.532928226123132
    chi = 67.5058919428627
    sigma_F = 0.43
    varphi = 1.0
    phi_K = 2.0
    phi_B = 0.01
    rho_A = 0.85
    rho_T = 0.85
    sigma_A = 0.02
    sigma_T = 0.02
    rho_M = 0.471960887628423
    rho_X = 0.184105004533005
    L11 = 0.102165095963401
    L21 = 0.097329018740155
    L22 = 0.0787794064628997
    A_M = 4.8550175444616
    A_D = 4.8550175444616
    A_X = 0.881789627075915
    A_T = 3.35853234263182
end;
