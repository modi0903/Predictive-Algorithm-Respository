function [TT_mu_value,TT_sigma_value,PPR,transition_time_seconds, mean_SINR_VHO] = CorrelatedShodowing4FUNn3GPP_VERSIONextract(HOM,HOM2,TTT,TTT2,v)

% --- Simulation Parameters ---
simulation_time= 500; 
T = 150; 
Ns= fix(simulation_time/(T/1000)); 
correlation_distance = 50; 
d = (T/1000)*(v/3.6); 

Ld0 = 114 + 20*log10(3.5) - 20*log10(2); 
gammap = 3.86; 
Pt = 33; 
SINR_threshold = -5; 
B = 20e6; 
F = 3; 
kTB = -174 + F + 10*log10(B); 
Noise_lin = 10^(kTB/10);

% --- First-Tier Hexagonal Layout ---
ISD = 3000; 
angles = (0:5) * (pi/3) - (pi/6);  
gNB_x = ISD * cos(angles);
gNB_y = ISD * sin(angles);

h_BS = 35;              
h_UE = 1.5;             
downtilt_deg = 10;              
boresight_angles_deg = rad2deg(angles) + 180; 

rho_0 = 2^(-d/correlation_distance); 
sigma_0 = 6; 
A = rho_0; 
B_shad = sqrt(sigma_0*sigma_0*(1-A*A));

TTTn=ceil(TTT/T);
TTTn2=ceil(TTT2/T);

transition_time_cumulative = [];
number_of_VHO = [];
ping_pong_VHO = [];
all_SINR_triggers = []; % NEW: Storage for SINR at execution

iter = 2000; 

for iterate = 1:iter
    VHO=[]; VHO2=[]; ind=[]; ind2=[]; ind3=[]; transition_time=[];
    VHOindex1 = 1; VHOindex2 = 1; 
    
    S0 = randn(1) * sigma_0; 
    Shad = zeros(1,Ns); 
    SINR = zeros(1,Ns); 
    Shad_inf = sigma_0 * randn(1,6);
    filteredSINR = zeros(1,Ns);
    beta=1/20; 
    
    for i = 1:Ns
        if i == 1, past = S0; else, past = Shad(i-1); end
        Shad(i) = A * past + B_shad * randn(1);
        ue_x = 1500 + i*d;   
        ue_y = 0;
        
        % Serving
        d_serve_km = max(sqrt(ue_x^2 + ue_y^2)/1000, 0.035);
        boresight_serving = atan2d(ue_y, ue_x);
        G_serve = compute3GPPGain(ue_x, ue_y, h_UE, 0, 0, h_BS, boresight_serving, downtilt_deg);
        P_rx_serve_dBm = Pt + G_serve - Ld0 - 10*gammap*log10(d_serve_km) - Shad(i);
        P_rx_serve_lin = 10^(P_rx_serve_dBm/10);
        
        % Interfering
        P_rx_inf_lin_total = 0;
        for k = 1:6
            Shad_inf(k) = A * Shad_inf(k) + B_shad * randn(1);
            d_inf_km = max(sqrt((ue_x - gNB_x(k))^2 + (ue_y - gNB_y(k))^2)/1000, 0.035);
            G_inf = compute3GPPGain(ue_x, ue_y, h_UE, gNB_x(k), gNB_y(k), h_BS, boresight_angles_deg(k), downtilt_deg);
            P_rx_inf_dBm = Pt + G_inf - Ld0 - 10*gammap*log10(d_inf_km) - Shad_inf(k);
            P_rx_inf_lin_total = P_rx_inf_lin_total + 10^(P_rx_inf_dBm/10);
        end
        
        SINR_linear = P_rx_serve_lin / (P_rx_inf_lin_total + Noise_lin);
        SINR(i) = 10*log10(SINR_linear);
        
        if i == 1, SINRpassato = -10; else, SINRpassato = filteredSINR(i-1); end
        filteredSINR(i) = beta*SINR(i) + (1-beta)*SINRpassato;
    end
    
    SINR = filteredSINR; 
    ind = crossing(SINR-(SINR_threshold+HOM));
    ind3 = crossing(SINR-(SINR_threshold+HOM+HOM2));
    l2 = length(ind);
    l3 = length(ind3);
    Nswitch = 1; 
    
    for j =1:Ns
        if Nswitch==1
           if ~isempty(find(ind==j, 1))
              jstar=find(ind==j, 1); 
              if ind(jstar) < Ns && SINR(ind(jstar)) - SINR(ind(jstar)+1) > 0 
                 if jstar<l2
                   if ind(jstar+1)-ind(jstar)> TTTn
                       VHO(VHOindex1)=ind(jstar); 
                       VHOindex1=VHOindex1+1;
                       Nswitch=0; 
                   end
                 else
                    if Ns-ind(jstar)> TTTn
                      VHO(VHOindex1)=ind(jstar); 
                      VHOindex1=VHOindex1+1;
                      Nswitch=0; 
                    end
                 end
              end          
           end
        else   
           if ~isempty(find(ind3==j, 1))               
              jstar=find(ind3==j, 1); 
              if ind3(jstar) < Ns && SINR(ind3(jstar)) - SINR(ind3(jstar)+1) < 0 
                if jstar<l3
                    if ind3(jstar+1)-ind3(jstar)> TTTn2
                        VHO2(VHOindex2)=ind3(jstar); 
                        VHOindex2=VHOindex2+1;
                        Nswitch=1; 
                    end
                else
                      if Ns-ind3(jstar)> TTTn2
                        VHO2(VHOindex2)=ind3(jstar); 
                        VHOindex2=VHOindex2+1;
                        Nswitch=1; 
                      end
                end
              end     
          end
        end 
    end
    
    ind2=crossing(SINR-SINR_threshold); 
    for j=1:length(VHO)
      if ~isempty(min(find(ind2>VHO(j), 1)))
        transition_time(j)=ind2(min(find(ind2>VHO(j), 1)))-VHO(j);
      else
        transition_time(j) = Ns-VHO(j);
      end
    end
    
    number_of_VHO=[number_of_VHO,length(VHO)];
    ping_pong_VHO=[ping_pong_VHO,length(VHO2)];
    transition_time_cumulative =[transition_time_cumulative, transition_time];
    
    % NEW: Extract exact SINR at execution point
    if ~isempty(VHO)
        all_SINR_triggers = [all_SINR_triggers, filteredSINR(VHO)];
    end
end

timeforfitting=transition_time_cumulative*T/1000;
timeforfitting=timeforfitting';
pd = fitdist(timeforfitting,'Normal');
    
PPR = sum(ping_pong_VHO)/sum(number_of_VHO);
TT_mu_value = pd.mu;
TT_sigma_value = pd.sigma;
transition_time_seconds = timeforfitting; 
mean_SINR_VHO = mean(all_SINR_triggers); % NEW: Final Output

end

function G = compute3GPPGain(x_ue, y_ue, h_ue, x_bs, y_bs, h_bs, boresight_deg, downtilt_deg)
    d_2d = sqrt((x_ue - x_bs)^2 + (y_ue - y_bs)^2);
    phi = atan2d(y_ue - y_bs, x_ue - x_bs);
    theta = atan2d(d_2d, h_bs - h_ue);
    delta_phi = mod((phi - boresight_deg) + 180, 360) - 180;
    delta_theta = theta - (90 - downtilt_deg);
    A_H = min(12 * (delta_phi / 65)^2, 30);
    A_V = min(12 * (delta_theta / 65)^2, 30);
    G = 14 - min(A_H + A_V, 30);
end
