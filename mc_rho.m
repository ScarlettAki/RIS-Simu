%% ρ的蒙特卡洛模拟
clear; clc; close all;

%% 仿真参数设置
num_samples = 100000;  % 蒙特卡洛样本数
sigma_h=1;

% 角度参数（可根据需要调整）
theta_in = deg2rad(60);   phi_in = deg2rad(10);
theta_out = deg2rad(30);  phi_out = deg2rad(180);
f=6e9; % 频率6 GHz
lambda=3e8/f; % 波长
omega=2*pi*f; % 角频率
miu=4*pi*1e-7; % 真空磁导率
epsilon=8.854e-12; % 真空介电常数
eta=377;%自由空间波阻抗
RIS_size=16; % RIS阵列大小 (32x32元件)
d_ris=lambda/2; % RIS单元边长 
d=lambda/2; %RIS单元间距

% 计算A和B系数（基于论文公式24）
delta_phi = phi_out - phi_in;
A_theta_theta = (cos(theta_in) + cos(theta_out)) * cos(delta_phi);
A_theta_phi = (1 + cos(theta_in)*cos(theta_out)) * sin(delta_phi);
A_phi_theta = -A_theta_phi;
A_phi_phi = A_theta_theta;

B_theta_theta = (cos(theta_in) - cos(theta_out)) * cos(delta_phi);
B_theta_phi = (1 - cos(theta_in)*cos(theta_out)) * sin(delta_phi);
B_phi_theta = B_theta_phi;
B_phi_phi = -B_theta_theta;

% 假设κ=1（归一化，不影响ρ的统计特性）
kappa = 1;

%% 蒙特卡洛仿真
rho_values = zeros(num_samples, 1);

for i = 1:num_samples
    % 生成信道系数（复高斯随机变量）
    h;
    % 计算C_A和C_B（基于论文公式）

    CA=1j*((cos(theta_in)+cos(theta_out))*cos(phi_out-phi_in)*(h_vv+h_hh)+(1+cos(theta_in)*cos(theta_out))*sin(phi_out-phi_in)*(h_vh-h_hv))*sinc((sin(phi_out)*sin(theta_out)+sin(phi_in)*sin(theta_in))*d_ris/lambda)*sinc((cos(phi_out)*sin(theta_out)+cos(phi_in)*sin(theta_in))*d_ris/lambda)*pi*2*d_ris*d_ris/lambda/lambda;
    CB=1j*((cos(theta_in)-cos(theta_out))*cos(phi_out-phi_in)*(h_vv-h_hh)+(1-cos(theta_in)*cos(theta_out))*sin(phi_out-phi_in)*(h_vh+h_hv))*sinc((sin(phi_out)*sin(theta_out)+sin(phi_in)*sin(theta_in))*d_ris/lambda)*sinc((cos(phi_out)*sin(theta_out)+cos(phi_in)*sin(theta_in))*d_ris/lambda)*pi*2*d_ris*d_ris/lambda/lambda;

    % 计算ρ
    rho_values(i) = abs(CB) / abs(CA);
end
rho_values = rho_values(rho_values < 10);
%% 统计分析
% 计算统计量
mean_rho = mean(rho_values);
median_rho = median(rho_values);
std_rho = std(rho_values);

% 计算累积概率
rho_thresholds = [0.1, 0.3, 0.5, 0.7, 1.0];
probabilities = zeros(size(rho_thresholds));

for j = 1:length(rho_thresholds)
    probabilities(j) = sum(rho_values <= rho_thresholds(j)) / num_samples;
end

%% 可视化结果
figure('Position', [100, 100, 1200, 500]);

% PDF比较
subplot(1,2,1);
[hist_counts, hist_edges] = histcounts(rho_values, 100, 'Normalization', 'pdf');
hist_centers = (hist_edges(1:end-1) + hist_edges(2:end)) / 2;

bar(hist_centers, hist_counts, 'FaceAlpha', 0.7, 'EdgeColor', 'none');
% hold on;
% plot(r, theoretical_pdf, 'r-', 'LineWidth', 2);
xlabel('Scattering Ratio \rho');
ylabel('Probability Density');
title('PDF of \rho: Monte Carlo vs Theoretical');
legend('Monte Carlo', 'Theoretical', 'Location', 'best');
grid on;

% CDF比较
subplot(1,2,2);
cdfplot(rho_values);
% hold on;
% plot(r, theoretical_cdf, 'r-', 'LineWidth', 2);
xlabel('Scattering Ratio \rho');
ylabel('Cumulative Probability');
title('CDF of \rho: Monte Carlo vs Theoretical');
legend('Monte Carlo', 'Theoretical', 'Location', 'best');
grid on;

%% 输出统计结果
fprintf('=== ρ的统计分析结果 ===\n');
fprintf('样本数: %d\n', num_samples);
fprintf('均值: %.4f\n', mean_rho);
fprintf('中位数: %.4f\n', median_rho);
fprintf('标准差: %.4f\n', std_rho);
fprintf('\n累积概率:\n');
for j = 1:length(rho_thresholds)
    fprintf('  P(ρ ≤ %.1f) = %.4f\n', rho_thresholds(j), probabilities(j));
end

%% ρ<1分析方案
rho_filtered = rho_values(rho_values < 1);

% 1. 基本统计
fprintf('=== ρ < 1 的详细分析 ===\n');
fprintf('总样本数: %d\n', num_samples);
fprintf('ρ < 1 的样本比例: %.4f\n', sum(rho_values < 1)/num_samples);
fprintf('ρ < 1 时的统计量:\n');
fprintf('  均值: %.4f\n', mean(rho_filtered));
fprintf('  中位数: %.4f\n', median(rho_filtered));
fprintf('  标准差: %.4f\n', std(rho_filtered));

% 2. PDF图
figure;
histogram(rho_filtered, 100, 'Normalization', 'pdf', 'FaceAlpha', 0.7);
xlabel('Scattering Ratio \rho');
ylabel('PDF');
grid on;

% 3. CDF图
figure;
[ecdf_x, ecdf_y] = ecdf(rho_filtered);
cdf_rho=cdfplot(rho_filtered);

xlabel('Scattering Ratio\rho');
ylabel('CDF');
title('')
grid on;

% 4. 关键概率标记
hold on;
thresholds = [0.25, 0.4, 0.75];
colors = ['r', 'g', 'b'];
for i = 1:length(thresholds)
    idx = find(ecdf_x >= thresholds(i), 1);
    prob = sum(rho_filtered <= thresholds(i)) / length(rho_filtered);
    if ~isempty(idx)
        plot(ecdf_x(idx), prob, '*', 'Color', colors(i), ...
             'MarkerSize', 6, 'LineWidth', 1);
    end
end
legend_strs = {'CDF'};
for i = 1:length(thresholds)
    legend_strs{end+1} = sprintf('\\rho=%.2f', thresholds(i));
end
legend(legend_strs, 'Location', 'best');

% 输出详细概率
fprintf('\n详细概率分析 (ρ < 1):\n');
for threshold = [0.3, 0.4, 0.75]
    prob = sum(rho_filtered <= threshold) / length(rho_filtered);
    fprintf('  P(ρ ≤ %.2f | ρ < 1) = %.4f\n', threshold, prob);
end

%% 典型累积概率划分点
typical_quantiles = [0.25, 0.5, 0.75, 0.9, 0.95, 0.99];
quantile_names = {'25%分位数', '中位数', '75%分位数', '90%分位数', '95%分位数', '99%分位数'};

% 计算对应的rho值
rho_quantiles = quantile(rho_filtered, typical_quantiles);

fprintf('=== 基于累积概率的典型划分点 ===\n');
for i = 1:length(typical_quantiles)
    fprintf('%s: ρ = %.4f (P(ρ ≤ %.4f) = %.2f%%)\n', ...
            quantile_names{i}, rho_quantiles(i), rho_quantiles(i), typical_quantiles(i)*100);
end