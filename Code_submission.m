 clear
 clc
 close all

N = 60000;
gamma = 52; 
beta = 0.8 * gamma; 
alpha = 0.1;  
m = 10;  
k = (1);  
ni = 36.5;  
theta = 2.5 * ni;  
rho = 10/N;  
I0 = 0;  
S0 = N - I0;  
V0 = 0;  
U0 = m * N - V0;  
Y0 = 0;  
psi = k * m * ni * N;  


time_final = 2;  


param = [gamma, beta, alpha, N, rho, m, psi, theta, ni];


X0 = [S0, I0, 0, U0, V0, Y0, I0, Y0];
time_span = linspace(0, time_final, 1000);  % Time span in years


rng(22);  

I_points_matr = [];
I_cum_points_matr = [];
Y_points_matr = [];
Y_cum_points_matr = [];

for i = 1:2e6
    prova = rand;
end

for sim = 1:10

    I_cur = I0;
    I_cum = I0;
    S_cur = S0;
    R_cur = N - I0 - S0;
    U_cur = m * N - V0;
    V_cur = V0;
    Y_cur = Y0;
    Y_cum = Y0;
    time = 0;


    weekly_interval = 1 / 52;  
    next_week = 0;

    
    time_points = [];
    I_points = [];
    I_cum_points = [];
    S_points = [];
    Y_points = [];
    Y_cum_points = [];
    R_points = [];
    U_points = [];
    V_points = [];

   
    time_points(end+1) = time;
    I_points(end+1) = I_cur;
    I_cum_points(end+1) = I_cum;
    S_points(end+1) = S_cur;
    Y_points(end+1) = Y_cur;
    Y_cum_points(end+1) = Y_cum;
    R_points(end+1) = R_cur;
    U_points(end+1) = U_cur;
    V_points(end+1) = V_cur;


    
    w = [
        alpha * R_cur;                             
        (beta / (m * N)) * S_cur * V_cur;          
        gamma * I_cur;                             
        psi;                                       
        (theta / N) * U_cur * (I_cur + Y_cur);     
        ni * U_cur;                                
        ni * V_cur;                                
        rho * N;                                   
        gamma * Y_cur                              
    ];
    a = sum(w);

    progress_times = [0.25, 0.5, 0.75, 1] * time_final;  
    progress_index = 1;

    while time < time_final && I_cur >= 0
        
        tau = -log(rand) / a;  
        time = time + tau;  

        if time >= time_final
            break;
        end

        
        c1 = rand;
        cumulative = cumsum(w) / a;  
        event = find(c1 <= cumulative, 1);

        
        switch event
            case 1  
                R_cur = R_cur - 1;
                S_cur = S_cur + 1;
            case 2  
                I_cur = I_cur + 1;
                I_cum = I_cum + 1;
                S_cur = S_cur - 1;
            case 3  
                I_cur = I_cur - 1;
                R_cur = R_cur + 1;
            case 4  
                U_cur = U_cur + 1;
            case 5  
                U_cur = U_cur - 1;
                V_cur = V_cur + 1;
            case 6  
                U_cur = U_cur - 1;
            case 7  
                V_cur = V_cur - 1;
            case 8  
                Y_cur = Y_cur + 1;
                Y_cum = Y_cum + 1;
            case 9 
                Y_cur = Y_cur - 1;
        end

        
        w = [
            alpha * R_cur;                              
            (beta / (m * N)) * S_cur * V_cur;          
            gamma * I_cur;                             
            psi;                                       
            (theta / N) * U_cur * (I_cur + Y_cur);     
            ni * U_cur;                                
            ni * V_cur;                                
            rho * N;                                   
            gamma * Y_cur                              
        ];
        a = sum(w);

        
        if time >= next_week
    time_points(end+1) = time;
    I_points(end+1) = I_cur;
    I_cum_points(end+1) = I_cum;
    S_points(end+1) = S_cur;
    Y_points(end+1) = Y_cur;
    Y_cum_points(end+1) = Y_cum;
    R_points(end+1) = R_cur;
    U_points(end+1) = U_cur;
    V_points(end+1) = V_cur;
            next_week = next_week + weekly_interval;
        end

        
        if progress_index <= length(progress_times) && time >= progress_times(progress_index)
            fprintf('Simulation %d: %.0f%% complete - Time: %.2f years, I(t): %.2f, S(t): %.2f, Y(t): %.2f\n', ...
                sim, (progress_index / length(progress_times)) * 100, ...
                time, I_cur, S_cur, Y_cur);
            progress_index = progress_index + 1;
        end
    end

    I_points_matr = [I_points_matr; I_points];
    I_cum_points_matr = [I_cum_points_matr; I_cum_points];
    Y_points_matr = [Y_points_matr; Y_points];
    Y_cum_points_matr = [Y_cum_points_matr; Y_cum_points];


end


function X_dot = SIRUV_det(t, X, param)
    gamma = param(1);
    beta = param(2);
    alpha = param(3);
    N = param(4);
    rho = param(5);
    m = param(6);
    psi = param(7);
    theta = param(8);
    ni = param(9);

    S = X(1);
    I = X(2);
    R = X(3);
    U = X(4);
    V = X(5);
    Y = X(6);
    I_cum = X(7);
    Y_cum = X(8);

    X_dot = zeros(8, 1);

    S_dot = alpha * R - (beta / (m * N)) * S * V;
    I_dot = (beta / (m * N)) * S * V - gamma * I;
    R_dot = gamma * I - alpha * R;
    U_dot = psi - (theta / N) * U * (I + Y) - ni * U;
    V_dot = (theta / N) * U * (I + Y) - ni * V;
    Y_dot = rho * N - gamma * Y;
    I_cum_dot = (beta / (m * N)) * S * V;
    Y_cum_dot = rho * N;

    X_dot = [S_dot; I_dot; R_dot; U_dot; V_dot; Y_dot; I_cum_dot; Y_cum_dot];
end
