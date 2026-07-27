function [TT_mu_value,TT_sigma_value,PPR,transition_time_seconds] = CorrelatedShodowing4FUNn_NoiseOnly(HOM,HOM2,TTT,TTT2,v,tau_exec)

% --- Simulation Parameters ---
simulation_time = 500; %s
T = 150; %ms
dt = T/1000; % 0.150 seconds
Ns = fix(simulation_time/dt);
correlation_distance = 50; % m
d = dt*(v/3.6); % m

% --- Pathloss & Noise Parameters ---
Ld1 = 6; %km
Ld0 = 114.1; % dB (3GPP TR 38.901 RMa NLoS)
gammap = 3.86; % path loss exponent
Pt = 33; % dBm
SINR_threshold = -5; % dB
B_bw = 20e6; % Hz
F = 3; % dB
kTB = -174 + F + 10*log10(B_bw); 
Noise_lin = 10^(kTB/10);
h_BS = 35; % m
h_UE = 1.5; % m
downtilt_deg = 10; % deg

% --- Shadowing Parameters ---
rho_0 = 2^(-d/correlation_distance); 
sigma_0 = 6; 
A = rho_0; 
B_shad = sqrt(sigma_0*sigma_0*(1-A*A));

TTTn = ceil(TTT/T);
TTTn2 = ceil(TTT2/T);
iter = 10000; % CORRECTED: 10,000 iterations
n_steps = round(tau_exec / dt);
beta = 1/20; 

% =========================================================================
% O(1) PRECOMPUTATION: No Interferers, Just Serving Cell
% =========================================================================
Ns_total = Ns + n_steps; 
ue_x_traj = 6000 + (1:Ns_total)*d; % CORRECTED: Start at 6000m for 14.5km map
Prx_serve_det = zeros(1, Ns_total);

for i = 1:Ns_total
    d_serve = max(sqrt(ue_x_traj(i)^2)/1000, 0.035);
    boresight_serving = atan2d(0, ue_x_traj(i));
    G_s = compute3GPPGain(ue_x_traj(i), 0, h_UE, 0, 0, h_BS, boresight_serving, downtilt_deg);
    Prx_serve_det(i) = 10^((Pt + G_s - Ld0 - 10*gammap*log10(d_serve))/10);
end

% =========================================================================
% MEMORY PRE-ALLOCATION
% =========================================================================
max_events = iter * 50;  
transition_time_cumulative = zeros(1, max_events);
number_of_VHO   = zeros(1, iter);
ping_pong_VHO   = zeros(1, iter);
tt_idx = 0;

for iterate = 1:iter
    % 1. Fast Shadowing (Serving Only)
    noise_serve = randn(1, Ns);
    S0 = randn(1) * sigma_0;
    Shad = filter(B_shad, [1, -A], noise_serve, A * S0);
    
    % 2. True SINR (Thermal Noise Only)
    P_serve_lin = Prx_serve_det(1:Ns) .* (10.^(-Shad / 10));
    SINR = 10*log10(P_serve_lin ./ Noise_lin);
    
    % 3. Fast L3 Filter
    filteredSINR = zeros(1, Ns);
    filteredSINR(1) = beta*SINR(1) + (1-beta)*-10;
    for i = 2:Ns
        filteredSINR(i) = beta*SINR(i) + (1-beta)*filteredSINR(i-1);
    end
    
    % 4. Serving Predictor (No Interference Tracker Needed)
    if n_steps == 0
        SINR_predicted = filteredSINR;
    else
        % CORRECTED: True Spatial Gradient Extrapolation (Removed Hallucination)
        lookback = 10;
        shifted_SINR = [ones(1, lookback)*filteredSINR(1), filteredSINR(1:end-lookback)];
        slope = (filteredSINR - shifted_SINR) / lookback; 
        projected_change = min(slope, 0) * n_steps; 
        SINR_predicted = filteredSINR + projected_change;
    end
    
    % 5. Asymmetric Logic & Adaptive TTT
    ind = crossing(SINR_predicted - (SINR_threshold + HOM));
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
            if j < Ns && SINR_predicted(j) - SINR_predicted(j+1) > 0
                if n_steps > 0
                    local_trend = slope(j);
                    projected_drop_TTT = local_trend * TTTn;
                    if projected_drop_TTT < -2.0
                        TTTn_effective = 0; 
                    else
                        urgency_ratio = min(max(-projected_drop_TTT / 2.0, 0), 1);
                        TTTn_effective = round(TTTn * (1 - urgency_ratio));
                    end
                else
                    TTTn_effective = TTTn; 
                end
                
                gap = (jstar < l2) * (ind(min(jstar+1, l2)) - j) + (jstar == l2) * (Ns - j);
                if gap > TTTn_effective
                    VHO(VHOindex1) = j; VHOindex1 = VHOindex1 + 1; Nswitch = 0;
                end
            end
        elseif Nswitch == 0 && etype == 2
            jstar = find(ind3 == j, 1);
            if j < Ns && filteredSINR(j) - filteredSINR(j+1) < 0
                gap = (jstar < l3) * (ind3(min(jstar+1, l3)) - j) + (jstar == l3) * (Ns - j);
                if gap > TTTn2
                    VHO2(VHOindex2) = j; VHOindex2 = VHOindex2 + 1; Nswitch = 1;
                end
            end
        end
    end

    % Transition Logging
    ind2 = crossing(filteredSINR - SINR_threshold); 
    transition_time = zeros(1, length(VHO));
    for j = 1:length(VHO)
      idx_match = find(ind2 > VHO(j), 1);
      if ~isempty(idx_match)
        transition_time(j) = ind2(idx_match) - VHO(j);
      else
        transition_time(j) = Ns - VHO(j);
      end
    end
    number_of_VHO(iterate)  = length(VHO);
    ping_pong_VHO(iterate)  = length(VHO2);
    n_new = length(transition_time);
    if n_new > 0
        transition_time_cumulative(tt_idx+1 : tt_idx+n_new) = transition_time;
        tt_idx = tt_idx + n_new;
    end
end

transition_time_cumulative = transition_time_cumulative(1:tt_idx);
transition_time_seconds = (transition_time_cumulative * T / 1000)';
if isempty(transition_time_seconds)
    error('No VHO events triggered.');
end
pd = fitdist(transition_time_seconds,'Normal');
PPR = sum(ping_pong_VHO)/sum(number_of_VHO);
TT_mu_value = pd.mu;
TT_sigma_value = pd.sigma;
end

function G = compute3GPPGain(x_ue, y_ue, h_ue, x_bs, y_bs, h_bs, boresight_deg, downtilt_deg)
    d_2d = sqrt((x_ue - x_bs)^2 + (y_ue - y_bs)^2);
    phi = atan2d(y_ue - y_bs, x_ue - x_bs);
    theta = atan2d(d_2d, h_bs - h_ue);
    delta_phi = mod((phi - boresight_deg) + 180, 360) - 180;
    delta_theta = theta - (90 - downtilt_deg);
    A_H = min(12 * (delta_phi / 65)^2, 30);
    A_V = min(12 * (delta_theta / 65)^2, 30);
    A_total = min(A_H + A_V, 30);
    G = 14 - A_total;
end
