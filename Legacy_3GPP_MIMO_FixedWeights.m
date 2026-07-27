function [TT_mu_value, TT_sigma_value, PPR, transition_time_seconds] = CorrelatedShodowing4FUNn_MIMO_FixedW(HOM,HOM2,TTT,TTT2,v,beta_val,N_H,N_V)

% --- Simulation Parameters ---
simulation_time  = 500;             
T                = 150;             
Ns               = fix(simulation_time / (T/1000));
correlation_distance = 50;          
d                = (T/1000) * (v/3.6); 

Ld0     = 114 + 20*log10(3.5) - 20*log10(2); 
gammap  = 3.86;                     
Pt      = 33;                       
SINR_threshold = -5;                
B       = 20e6;                     
F       = 3;                        
kTB     = -174 + F + 10*log10(B);   
Noise_lin = 10^(kTB/10);

% --- First-Tier Hexagonal Layout ---
ISD     = 3000;                     
angles  = (0:5) * (pi/3) - (pi/6);  
gNB_x   = ISD * cos(angles);
gNB_y   = ISD * sin(angles);

h_BS             = 35;              
h_UE             = 1.5;             
downtilt_deg     = 10;              
boresight_angles_deg = rad2deg(angles) + 180; 

fixed_phi_interferer   = boresight_angles_deg;          
fixed_theta_interferer = repmat(90 - downtilt_deg, 1, 6); 

rho_0  = 2^(-d / correlation_distance);
sigma_0 = 6;                        
A      = rho_0;
B_shad = sqrt(sigma_0^2 * (1 - A^2));

TTTn  = ceil(TTT  / T);
TTTn2 = ceil(TTT2 / T);

transition_time_cumulative = [];
number_of_VHO  = [];
ping_pong_VHO  = [];
iter = 2000;

for iterate = 1:iter
    VHO = []; VHO2 = []; ind = []; ind2 = []; ind3 = []; transition_time = [];
    VHOindex1 = 1; VHOindex2 = 1;

    S0       = randn(1) * sigma_0;
    Shad     = zeros(1, Ns);
    SINR     = zeros(1, Ns);
    Shad_inf = sigma_0 * randn(1, 6);
    filteredSINR = zeros(1, Ns);
    beta     = beta_val;                

    for i = 1:Ns
        if i == 1, past = S0; else, past = Shad(i-1); end
        Shad(i) = A * past + B_shad * randn(1);
        ue_x = 1500 + i * d;   
        ue_y = 0;

        d_serve_km     = max(sqrt(ue_x^2 + ue_y^2) / 1000, 0.035);
        boresight_serve = atan2d(ue_y, ue_x);
        target_phi_serve   = boresight_serve;
        target_theta_serve = atan2d(sqrt(ue_x^2 + ue_y^2), h_BS - h_UE);

        G_serve = computeMIMOGain_FW(ue_x, ue_y, h_UE, 0, 0, h_BS, boresight_serve, downtilt_deg, target_phi_serve, target_theta_serve, N_H, N_V);

        P_rx_serve_dBm = Pt + G_serve - Ld0 - 10*gammap*log10(d_serve_km) - Shad(i);
        P_rx_serve_lin = 10^(P_rx_serve_dBm / 10);

        P_rx_inf_lin_total = 0;
        for k = 1:6
            Shad_inf(k) = A * Shad_inf(k) + B_shad * randn(1);
            d_inf_km = max(sqrt((ue_x - gNB_x(k))^2 + (ue_y - gNB_y(k))^2) / 1000, 0.035);

            G_inf = computeMIMOGain_FW(ue_x, ue_y, h_UE, gNB_x(k), gNB_y(k), h_BS, boresight_angles_deg(k), downtilt_deg, fixed_phi_interferer(k), fixed_theta_interferer(k), N_H, N_V);

            P_rx_inf_dBm = Pt + G_inf - Ld0 - 10*gammap*log10(d_inf_km) - Shad_inf(k);
            P_rx_inf_lin_total = P_rx_inf_lin_total + 10^(P_rx_inf_dBm / 10);
        end

        SINR_linear  = P_rx_serve_lin / (P_rx_inf_lin_total + Noise_lin);
        SINR(i)      = 10 * log10(SINR_linear);

        if i == 1, SINRpassato = -10; else, SINRpassato = filteredSINR(i-1); end
        filteredSINR(i) = beta * SINR(i) + (1 - beta) * SINRpassato;
    end 

    SINR = filteredSINR;
    ind  = crossing(SINR - (SINR_threshold + HOM));
    ind3 = crossing(SINR - (SINR_threshold + HOM + HOM2));
    l2   = length(ind);
    l3   = length(ind3);
    Nswitch = 1;  

    for j = 1:Ns
        if Nswitch == 1
            if ~isempty(find(ind == j, 1))
                jstar = find(ind == j, 1);
                if ind(jstar) < Ns && SINR(ind(jstar)) - SINR(ind(jstar)+1) > 0
                    if jstar < l2
                        if ind(jstar+1) - ind(jstar) > TTTn
                            VHO(VHOindex1) = ind(jstar);
                            VHOindex1 = VHOindex1 + 1;
                            Nswitch = 0;
                        end
                    else
                        if Ns - ind(jstar) > TTTn
                            VHO(VHOindex1) = ind(jstar);
                            VHOindex1 = VHOindex1 + 1;
                            Nswitch = 0;
                        end
                    end
                end
            end
        else
            if ~isempty(find(ind3 == j, 1))
                jstar = find(ind3 == j, 1);
                if ind3(jstar) < Ns && SINR(ind3(jstar)) - SINR(ind3(jstar)+1) < 0
                    if jstar < l3
                        if ind3(jstar+1) - ind3(jstar) > TTTn2
                            VHO2(VHOindex2) = ind3(jstar);
                            VHOindex2 = VHOindex2 + 1;
                            Nswitch = 1;
                        end
                    else
                        if Ns - ind3(jstar) > TTTn2
                            VHO2(VHOindex2) = ind3(jstar);
                            VHOindex2 = VHOindex2 + 1;
                            Nswitch = 1;
                        end
                    end
                end
            end
        end
    end 

    ind2 = crossing(SINR - SINR_threshold);
    for j = 1:length(VHO)
        idx_next_drop = find(ind2 > VHO(j), 1);
        if ~isempty(idx_next_drop)
            transition_time(j) = ind2(idx_next_drop) - VHO(j);
        else
            transition_time(j) = Ns - VHO(j);
        end
    end

    number_of_VHO          = [number_of_VHO,  length(VHO)];
    ping_pong_VHO          = [ping_pong_VHO,   length(VHO2)];
    transition_time_cumulative = [transition_time_cumulative, transition_time];

end 

timeforfitting = (transition_time_cumulative * T / 1000)';
pd = fitdist(timeforfitting, 'Normal');

PPR            = sum(ping_pong_VHO) / sum(number_of_VHO);
TT_mu_value    = pd.mu;
TT_sigma_value = pd.sigma;
transition_time_seconds = timeforfitting;

end 

function G = computeMIMOGain_FW(x_ue, y_ue, h_ue, x_bs, y_bs, h_bs, boresight_deg, downtilt_deg, target_phi, target_theta, N_H, N_V)       
    G_element_max = 8;  

    d_2d     = sqrt((x_ue - x_bs)^2 + (y_ue - y_bs)^2);
    phi      = atan2d(y_ue - y_bs, x_ue - x_bs);       
    theta    = atan2d(d_2d, h_bs - h_ue);               

    delta_phi   = mod((phi - boresight_deg) + 180, 360) - 180;
    delta_theta = theta - (90 - downtilt_deg);
    A_H = min(12 * (delta_phi   / 65)^2, 30);
    A_V = min(12 * (delta_theta / 65)^2, 30);
    G_element = G_element_max - min(A_H + A_V, 30);

    delta_phi_steer   = mod((phi - target_phi) + 180, 360) - 180;
    delta_theta_steer = theta - target_theta;

    psi_H = pi * sind(delta_phi_steer);
    psi_V = pi * sind(delta_theta_steer);

    if abs(psi_H) < 1e-6
        AF_H = 1;
    else
        AF_H = (sin(N_H * psi_H / 2) / (N_H * sin(psi_H / 2)))^2;
    end

    if abs(psi_V) < 1e-6
        AF_V = 1;
    else
        AF_V = (sin(N_V * psi_V / 2) / (N_V * sin(psi_V / 2)))^2;
    end

    AF_total_linear = N_H * N_V * AF_H * AF_V;
    AF_dB = 10 * log10(max(AF_total_linear, 1e-4)); 

    G = G_element + AF_dB;
end
