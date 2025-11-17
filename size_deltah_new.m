% 参数初始化 
f = 6e9; % 频率6 GHz
lambda = 3e8/f; % 波长
d = lambda/2; % RIS单元间距 (半波长)
d_ris=lambda/2;
theta_in =60; % ZOA入射角
theta_out = 30; % 观测角
theta_target = 30; % ZOD出射角
phi_in =10; % AOA方位角
phi_out = 180; % 观测方位角
phi_target = 180;% AOD方位角

% 定义入射/目标方向向量
r_in = [sind(theta_in) * cosd(phi_in), sind(theta_in) * sind(phi_in), cosd(theta_in)];
r_target = [sind(theta_target) * cosd(phi_target), sind(theta_target) * sind(phi_target), cosd(theta_target)];

% 随机的信道参数
% h;

% 计算CA和CB - 只需计算一次
CA=1j*((cosd(theta_in)+cosd(theta_target))*cosd(phi_target-phi_in)*(h_vv+h_hh)+(1+cosd(theta_in)*cosd(theta_target))*sind(phi_target-phi_in)*(h_vh-h_hv))*sinc((sind(phi_out)*sind(theta_out)+sind(phi_in)*sind(theta_in))*d_ris/lambda)*sinc((cosd(phi_out)*sind(theta_out)+cosd(phi_in)*sind(theta_in))*d_ris/lambda)*pi*2*d_ris*d_ris/lambda/lambda;
CB=1j*((cosd(theta_in)-cosd(theta_target))*cosd(phi_target-phi_in)*(h_vv-h_hh)+(1-cosd(theta_in)*cosd(theta_target))*sind(phi_target-phi_in)*(h_vh+h_hv))*sinc((sind(phi_out)*sind(theta_out)+sind(phi_in)*sind(theta_in))*d_ris/lambda)*sinc((cosd(phi_out)*sind(theta_out)+cosd(phi_in)*sind(theta_in))*d_ris/lambda)*pi*2*d_ris*d_ris/lambda/lambda;

disp(abs(CB)/abs(CA)) 

% 预计算每个位置的相位差
rissize = 100;
ris_range = 1:rissize;
hmax_gm = zeros(1, rissize);
hmax_pa = zeros(1, rissize);

% 预先计算所有可能的位置
max_size = rissize;
[x, y] = meshgrid(0:max_size-1, 0:max_size-1);
dx = x * d;
dy = y * d;

% 预先计算所有位置的几何相位差
phase_delta = 2*pi/lambda * (dx*(r_in(1)+r_target(1)) + dy*(r_in(2)+r_target(2)));

for t = 1:rissize
    % 获取当前RIS大小的子网格
    current_indices = 1:t;
    current_phase = phase_delta(current_indices, current_indices);
    
    % 计算阵列因子 D
    D = sum(exp(1j * current_phase(:)));
    
    % GM策略增益
    hmax_gm(t) = t*t * abs(CA) + abs(CB) * abs(D);
    
    % PA策略增益 - 根据理论公式修正
    % 理论公式: sum_{x,y} sqrt(|CA|^2 - |CB|^2 * sin^2(psi_{x,y})) + |CB||D|
    % 其中 psi_{x,y} = Δψ^{path}_{x,y} - arg(D)
    psi = current_phase - angle(D);
    if abs(CA)^2 - abs(CB)^2 * sin(psi).^2>=0
        hmax_pa(t) = sum(sqrt(abs(CA)^2 - abs(CB)^2 * sin(psi).^2), 'all') + abs(CB) * abs(D);
    else
        hmax_pa(t) = sqrt(abs(CB)^2 - abs(CA)^2 )*abs(D);
    end

end

% 绘制结果

figure
semilogx(ris_range.^2, 20*log10(hmax_gm/(pi*4*2*d_ris*d_ris/lambda/lambda)), 'b-', 'LineWidth', 1.5);
hold on;
semilogx(ris_range.^2, 20*log10(hmax_pa/(pi*4*2*d_ris*d_ris/lambda/lambda)), 'r--', 'LineWidth', 1.5);
xlabel('RIS Size N');
ylabel('Gain (dB)');
legend('GM', 'PA','Location','SouthEast');


grid on;

figure
dB_advantage = 20*log10(hmax_gm ./ hmax_pa);
semilogx(ris_range.^2, dB_advantage, 'LineWidth', 1.5, 'Color', 'red');
xlabel('RIS Size N');
ylabel('GM Advantage (dB)');


grid on;


% 设置图形大小以便更好地查看
set(gcf, 'Position', [100, 100, 800, 600]);




rho_range=linspace(0, 1, 1001);
dB_advantage = zeros(1, length(rho_range));
D = sum(exp(1j * phase_delta(:)));
for t=1:length(rho_range)
    rho=rho_range(t);
    % GM策略增益
    hmax_gm = 10000 * 1 + rho * abs(D);
    
    % PA策略增益 - 根据理论公式修正
    % 理论公式: sum_{x,y} sqrt(|CA|^2 - |CB|^2 * sin^2(psi_{x,y})) + |CB||D|
    % 其中 psi_{x,y} = Δψ^{path}_{x,y} - arg(D)
    psi = phase_delta - angle(D);
    if (1^2 - rho^2 * sin(psi).^2)>=0
        hmax_pa = sum(sqrt(1^2 - rho^2 * sin(psi).^2), 'all') + rho * abs(D);
    else
        hmax_pa= sqrt(rho^2 - 1^2 )*abs(D);
    end
    
    dB_advantage(t) = 20*log10(hmax_gm ./ hmax_pa);
end
plot(rho_range, dB_advantage)