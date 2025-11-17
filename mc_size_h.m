% 参数初始化 
f = 6e9; % 频率6 GHz
lambda = 3e8/f; % 波长
d = lambda/2; % RIS单元间距 (半波长)

theta_in =60; % ZOA入射角
theta_out = 30; % 观测角
theta_target = 30; % ZOD出射角
phi_in =10; % AOA方位角
phi_out = 180; % 观测方位角
phi_target = 180;% AOD方位角

% 定义入射/目标方向向量
r_in = [sind(theta_in) * cosd(phi_in), sind(theta_in) * sind(phi_in), cosd(theta_in)];
r_target = [sind(theta_target) * cosd(phi_target), sind(theta_target) * sind(phi_target), cosd(theta_target)];

% Monte Carlo 次数
mc_runs = 500;  

% RIS size范围
rissize = 100;
ris_range = 1:rissize;

% 结果存储 (平均值)
hmax_gm_avg = zeros(1, rissize);
hmax_pa_avg = zeros(1, rissize);

% 预先计算所有可能的位置
max_size = rissize;
[x, y] = meshgrid(0:max_size-1, 0:max_size-1);
dx = x * d;
dy = y * d;

% 预先计算所有位置的几何相位差
phase_delta = 2*pi/lambda * (dx*(r_in(1)+r_target(1)) + dy*(r_in(2)+r_target(2)));

% Monte Carlo 仿真
for mc = 1:mc_runs
    
    % 随机生成信道系数 (复高斯/瑞利分布)
    h_vv = (randn+1j*randn)/sqrt(2);
    h_hh = (randn+1j*randn)/sqrt(2);
    h_vh = (randn+1j*randn)/sqrt(2);
    h_hv = (randn+1j*randn)/sqrt(2);
    
    % 计算CA和CB
    CA = ((cosd(theta_in)+cosd(theta_out))*cosd(phi_target-phi_in)*(h_vv+h_hh) + ...
         (1+cosd(theta_in)*cosd(theta_out))*sind(phi_target-phi_in)*(h_vh-h_hv)) * ...
         sinc(sind(phi_out)*sind(theta_out)/2)*sinc(cosd(phi_out)*sind(theta_out)/2)*1j*pi/2;
     
    CB = ((cosd(theta_in)-cosd(theta_out))*cosd(phi_target-phi_in)*(h_vv-h_hh) + ...
         (1-cosd(theta_in)*cosd(theta_out))*sind(phi_target-phi_in)*(h_vh+h_hv)) * ...
         sinc(sind(phi_out)*sind(theta_out)/2)*sinc(cosd(phi_out)*sind(theta_out)/2)*1j*pi/2;
    
    for t = 1:rissize
        % 获取当前RIS大小的子网格
        current_indices = 1:t;
        current_phase = phase_delta(current_indices, current_indices);
        
        % 计算阵列因子 D
        D = sum(exp(1j * current_phase(:)));
        
        % GM策略增益
        hmax_gm_avg(t) = hmax_gm_avg(t) + (t*t * abs(CA) + abs(CB) * abs(D));
        
        % PA策略增益
        psi = current_phase - angle(D);
        hmax_pa_avg(t) = hmax_pa_avg(t) + ...
            (sum(sqrt(abs(CA)^2 - abs(CB)^2 * sin(psi).^2), 'all') + abs(CB) * abs(D));
    end
end

% 平均化
hmax_gm_avg = hmax_gm_avg / mc_runs;
hmax_pa_avg = hmax_pa_avg / mc_runs;

% 绘制结果
figure
semilogx(ris_range.^2, 20*log10(hmax_gm_avg), 'b-', 'LineWidth', 1.5);
hold on;
semilogx(ris_range.^2, 20*log10(hmax_pa_avg), 'r--', 'LineWidth', 1.5);
xlabel('RIS Size N');
ylabel('Average Gain (dB)');
legend('GM', 'PA','Location','SouthEast');
grid on;

figure
dB_advantage = 20*log10(hmax_gm_avg ./ hmax_pa_avg);
semilogx(ris_range.^2, dB_advantage, 'LineWidth', 1.5, 'Color', 'red');
xlabel('RIS Size N');
ylabel('GM Advantage (dB)');
grid on;