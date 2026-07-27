function [TT_mu_value,TT_sigma_value,PPR,transition_time_seconds] = CorrelatedShodowing4FUNn3GPP_VERSIONwithoutdynamicGserve(HOM,HOM2,TTT,TTT2,v)

% --- Simulation Parameters ---
simulation_time = 500; T = 150; dt = T/1000; Ns = fix(simulation_time/dt);
correlation_distance = 50; d = dt*(v/3.6); 
Ld0 = 114.1; gammap = 3.86; Pt = 33; SINR_threshold = -5; 
B_bw = 20e6; F = 3; kTB = -174 + F + 10*log10(B_bw); Noise_lin = 10^(kTB/10);

% --- True 14.5km Macro-Cell Geometry ---
ISD = 14500; angles = [-pi/6,pi/6,pi/2,-pi/2];
gNB_x = ISD * cos(angles); gNB_y = ISD * sin(angles);
h_BS = 35; h_UE = 1.5; downtilt_deg = 10; 
boresight_angles_deg = [150, 270, 270, 30];

rho_0 = 2^(-d/correlation_distance); sigma_0 = 6; A = rho_0; B_shad = sqrt(sigma_0^2*(1-A^2));
TTTn = ceil(TTT/T); TTTn2 = ceil(TTT2/T);
iter = 10000; beta = 1/20; 

% =========================================================================
% O(1) PRECOMPUTATION: Serving and Interfering Cells
% =========================================================================
ue_x_traj = 6000 + (1:Ns)*d;
Prx_serve_det = zeros(1, Ns); Prx_inf_det = zeros(6, Ns);

for i = 1:Ns
    d_serve = max(sqrt(ue_x_traj(i)^2)/1000, 0.035);
    G_s = compute3GPPGain(ue_x_traj(i), 0, h_UE, 0, 0, h_BS, atan2d(0, ue_x_traj(i)), downtilt_deg);
    Prx_serve_det(i) = 10^((Pt + G_s - Ld0 - 10*gammap*log10(d_serve))/10);
    for k = 1:4
        d_inf = max(sqrt((ue_x_traj(i) - gNB_x(k))^2 + (0 - gNB_y(k))^2)/1000, 0.035);
        G_inf = compute3GPPGain(ue_x_traj(i), 0, h_UE, gNB_x(k), gNB_y(k), h_BS, boresight_angles_deg(k), downtilt_deg);
        Prx_inf_det(k, i) = 10^((Pt + G_inf - Ld0 - 10*gammap*log10(d_inf))/10);
    end
end

% =========================================================================
% MEMORY PRE-ALLOCATION
% =========================================================================
max_events = iter * 50;  
transition_time_cumulative = zeros(1, max_events);
number_of_VHO = zeros(1, iter); ping_pong_VHO = zeros(1, iter); tt_idx = 0;

for iterate = 1:iter
    noise_serve = randn(1, Ns); noise_inf = randn(6, Ns);
    S0 = randn(1) * sigma_0; Shad_inf_0 = randn(6,1) * sigma_0;

    Shad = filter(B_shad, [1, -A], noise_serve, A * S0);
    Shad_inf = zeros(6, Ns);
    for k=1:4
        Shad_inf(k,:) = filter(B_shad, [1, -A], noise_inf(k,:), A * Shad_inf_0(k));
    end
    
    P_serve_lin = Prx_serve_det .* (10.^(-Shad / 10));
    P_inf_lin_total = sum(Prx_inf_det .* (10.^(-Shad_inf / 10)), 1);
    SINR = 10*log10(P_serve_lin ./ (P_inf_lin_total + Noise_lin));
    
    filteredSINR = zeros(1, Ns); filteredSINR(1) = beta*SINR(1) + (1-beta)*-10;
    for i = 2:Ns
        filteredSINR(i) = beta*SINR(i) + (1-beta)*filteredSINR(i-1); 
    end
    
    ind = crossing(filteredSINR - (SINR_threshold + HOM));
    ind3 = crossing(filteredSINR - (SINR_threshold + HOM + HOM2));
    
    l2 = length(ind); l3 = length(ind3);
    if isempty(ind) && isempty(ind3)
        events = [];
    else
        events = [ind', ones(l2, 1); ind3', 2*ones(l3, 1)];
        events = sortrows(events, 1)';
    end

    VHO=[]; VHO2=[]; VHOindex1 = 1; VHOindex2 = 1; Nswitch = 1;
    for ei = 1:size(events, 2)
        j = events(1, ei); etype = events(2, ei);
        if Nswitch == 1 && etype == 1
            jstar = find(ind == j, 1);
            if j < Ns && filteredSINR(j) - filteredSINR(j+1) > 0
                if jstar < l2
                    gap = ind(jstar+1) - j;
                else
                    gap = Ns - j;
                end
                
                if gap > TTTn
                    VHO(VHOindex1) = j; VHOindex1 = VHOindex1 + 1; Nswitch = 0;
                end
            end
        elseif Nswitch == 0 && etype == 2
            jstar = find(ind3 == j, 1);
            if j < Ns && filteredSINR(j) - filteredSINR(j+1) < 0
                if jstar < l3
                    gap = ind3(jstar+1) - j;
                else
                    gap = Ns - j;
                end
                
                if gap > TTTn2
                    VHO2(VHOindex2) = j; VHOindex2 = VHOindex2 + 1; Nswitch = 1;
                end
            end
        end
    end

    ind2 = crossing(filteredSINR - SINR_threshold); transition_time = zeros(1, length(VHO));
    for j = 1:length(VHO)
      idx_match = find(ind2 > VHO(j), 1);
      if ~isempty(idx_match)
          transition_time(j) = ind2(idx_match) - VHO(j);
      else 
          transition_time(j) = Ns - VHO(j); 
      end
    end
    number_of_VHO(iterate) = length(VHO); ping_pong_VHO(iterate) = length(VHO2);
    n_new = length(transition_time);
    if n_new > 0
        transition_time_cumulative(tt_idx+1 : tt_idx+n_new) = transition_time;
        tt_idx = tt_idx + n_new;
    end
end

transition_time_seconds = (transition_time_cumulative(1:tt_idx) * T / 1000)';

if isempty(transition_time_seconds)
    pd = makedist('Normal', 'mu', 0, 'sigma', 0);
else
    pd = fitdist(transition_time_seconds,'Normal');
end

PPR = sum(ping_pong_VHO)/max(sum(number_of_VHO), 1); 
TT_mu_value = pd.mu; TT_sigma_value = pd.sigma;
end

function G = compute3GPPGain(x_ue, y_ue, h_ue, x_bs, y_bs, h_bs, boresight_deg, downtilt_deg)
    d_2d = sqrt((x_ue - x_bs)^2 + (y_ue - y_bs)^2); phi = atan2d(y_ue - y_bs, x_ue - x_bs);
    theta = atan2d(d_2d, h_bs - h_ue); delta_phi = mod((phi - boresight_deg) + 180, 360) - 180;
    delta_theta = theta - (90 - downtilt_deg);
    G = 14 - min(min(12 * (delta_phi / 65)^2, 30) + min(12 * (delta_theta / 65)^2, 30), 30);
end
