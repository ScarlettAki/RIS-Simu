% 定义频率范围
freq_range = linspace(1e9, 25e9, 1e4); 

% 固定RIS物理尺寸
ris_size = 32; 
N = ris_size * ris_size;
% 单元间距
d = 0.05;
% 单元边长
d_ris = 0.03;

theta_in =60; % ZOA入射角
theta_out = 30; % 观测角
theta_target = 30; % ZOD出射角
phi_in =10; % AOA方位角
phi_out = 180; % 观测方位角
phi_target = 180;% AOD方位角



r_in = [sind(theta_in) * cosd(phi_in), sind(theta_in) * sind(phi_in), cosd(theta_in)];
r_target = [sind(theta_target) * cosd(phi_target), sind(theta_target) * sind(phi_target), cosd(theta_target)];


h_gm = zeros(1,length(freq_range));
h_pa = zeros(1,length(freq_range));


for f_idx = 1:length(freq_range)
    f = freq_range(f_idx);
    lambda = 3e8/f;
    kappa=1j*sinc((sind(phi_out)*sind(theta_target)+sind(phi_in)*sind(theta_in))*d_ris/lambda)*sinc((cosd(phi_out)*sind(theta_target)+cosd(phi_in)*sind(theta_in))*d_ris/lambda)*pi*2*d_ris*d_ris/lambda/lambda;
    CA=kappa*((cosd(theta_in)+cosd(theta_target))*cosd(phi_target-phi_in)*(h_vv+h_hh)+(1+cosd(theta_in)*cosd(theta_target))*sind(phi_target-phi_in)*(h_vh-h_hv));
    CB=kappa*((cosd(theta_in)-cosd(theta_target))*cosd(phi_target-phi_in)*(h_vv-h_hh)+(1-cosd(theta_in)*cosd(theta_target))*sind(phi_target-phi_in)*(h_vh+h_hv));

    % 计算阵列因子D
    [x, y] = meshgrid(0:ris_size-1, 0:ris_size-1);
    dx = x * d; dy = y * d;
    current_phase = 2*pi/lambda * (dx*(r_in(1)+r_target(1)) + dy*(r_in(2)+r_target(2)));
    sigpath= sum(exp(1j * current_phase(:)));
    psi = current_phase - angle(sigpath);
    % 计算当前频率下的性能
    h_gm(f_idx)=(N*abs(CA) + abs(CB) * abs(sigpath))/(pi*4*2*d_ris*d_ris/lambda/lambda);
    h_pa(f_idx)= (sum(sqrt(abs(CA)^2 - abs(CB)^2 * sin(psi).^2), 'all') + abs(CB) * abs(sigpath))/(pi*4*2*d_ris*d_ris/lambda/lambda);
end

figure
plot(freq_range,20*log10(h_pa),'DisplayName','DM\_PA,32x32', 'LineWidth', 1,LineStyle='--',Color=[0.96 0.33 0.08]);
hold on
plot(freq_range,20*log10(h_gm),'DisplayName','SAA,32x32', 'LineWidth', 1,LineStyle='-',Color=[0 0.63 0.95]);
grid on
lines=findobj(gca,'Type','line');
lines=flipud(lines);
legend(lines,{lines.DisplayName},'Location','SouthEast');
xlabel('f (Hz)');
ylabel('Gain (dB)');



% 固定RIS物理尺寸
ris_size = 64; 
N = ris_size * ris_size;

h_gm = zeros(1,length(freq_range));
h_pa = zeros(1,length(freq_range));


for f_idx = 1:length(freq_range)
    f = freq_range(f_idx);
    lambda = 3e8/f;
    kappa=1j*sinc((sind(phi_out)*sind(theta_target)+sind(phi_in)*sind(theta_in))*d_ris/lambda)*sinc((cosd(phi_out)*sind(theta_target)+cosd(phi_in)*sind(theta_in))*d_ris/lambda)*pi*2*d_ris*d_ris/lambda/lambda;
    CA=kappa*((cosd(theta_in)+cosd(theta_target))*cosd(phi_target-phi_in)*(h_vv+h_hh)+(1+cosd(theta_in)*cosd(theta_target))*sind(phi_target-phi_in)*(h_vh-h_hv));
    CB=kappa*((cosd(theta_in)-cosd(theta_target))*cosd(phi_target-phi_in)*(h_vv-h_hh)+(1-cosd(theta_in)*cosd(theta_target))*sind(phi_target-phi_in)*(h_vh+h_hv));

    % 计算阵列因子D
    [x, y] = meshgrid(0:ris_size-1, 0:ris_size-1);
    dx = x * d; dy = y * d;
    current_phase = 2*pi/lambda * (dx*(r_in(1)+r_target(1)) + dy*(r_in(2)+r_target(2)));
    sigpath= sum(exp(1j * current_phase(:)));
    psi = current_phase - angle(sigpath);
    % 计算当前频率下的性能
    h_gm(f_idx)=(N*abs(CA) + abs(CB) * abs(sigpath))/(pi*4*2*d_ris*d_ris/lambda/lambda);
    h_pa(f_idx)= (sum(sqrt(abs(CA)^2 - abs(CB)^2 * sin(psi).^2), 'all') + abs(CB) * abs(sigpath))/(pi*4*2*d_ris*d_ris/lambda/lambda);
end

plot(freq_range,20*log10(h_pa),'DisplayName','DM\_PA,64x64', 'LineWidth',1, 'Color', 'r',LineStyle='--');
hold on
plot(freq_range,20*log10(h_gm),'DisplayName','SAA,64x64', 'LineWidth', 1, 'Color', 'b',LineStyle='-');
grid on
lines=findobj(gca,'Type','line');
lines=flipud(lines);
legend(lines,{lines.DisplayName},'Location','SouthEast');
xlabel('f (Hz)');
ylabel('Gain (dB)');


% figure
% dB_advantage = 20*log10(h_gm ./ h_pa);
% plot(freq_range, dB_advantage,'LineWidth', 1.5, 'Color', 'red');
% xlabel('f (Hz)');
% ylabel('GM Advantage (dB)');
% grid on;
% 





theta_out_range = linspace(0, 90, 361); % 观测角

freq_range = [2e9, 6e9, 12e9]; % 涵盖Sub-6GHz到毫米波频段


figure
hold on
tag='SAA';
colorset=[[0.96 0.33 0.08];[0 0.63 0.95];[0.49 0.73 0.02]];
for f_idx = 1:length(freq_range)
    f = freq_range(f_idx);
    lambda = 3e8/f;
    Fvv=zeros(1,length(theta_out_range));
    Fvh=zeros(1,length(theta_out_range));
    Fhv=zeros(1,length(theta_out_range));
    Fhh=zeros(1,length(theta_out_range));
    normal_gain=zeros(1,length(theta_out_range));
    [x, y] = meshgrid(0:ris_size-1, 0:ris_size-1);
    dx = x * d; dy = y * d;
    current_phase = 2*pi/lambda * (dx*(r_in(1)+r_target(1)) + dy*(r_in(2)+r_target(2)));
    sigpath= sum(exp(1j * current_phase(:)));
    for t = 1:length(theta_out_range)
        theta_out = theta_out_range(t);
        r_out = [sind(theta_out) * cosd(phi_out), sind(theta_out) * sind(phi_out), cosd(theta_out)];

        fvv=zeros(ris_size,ris_size);
        fhh=zeros(ris_size,ris_size);
        fhv=zeros(ris_size,ris_size);
        fvh=zeros(ris_size,ris_size);

        R_real=zeros(ris_size,ris_size);
        R_ideal = zeros(ris_size,ris_size);
        for i = 1:ris_size
            for j = 1:ris_size
                %%%%%%%%%%%%DM_GM%%%%%%%%%%%%%%%%%%
                R_ideal(i,j) = exp(1j*angle(CB)+1j*angle(sigpath)-1j*angle(CA)-2j*pi/lambda*(dx(i,j)*(r_in(1)+r_target(1))+dy(i,j)*(r_in(2)+r_target(2))));

                fhh(i,j)=1j*((1+R_ideal(i,j))*cosd(theta_out)-(1-R_ideal(i,j))*cosd(theta_in))*cosd(phi_out-phi_in)*sinc((sind(phi_out)*sind(theta_out)+sind(phi_in)*sind(theta_in))*d_ris/lambda)*sinc((cosd(phi_out)*sind(theta_out)+cosd(phi_in)*sind(theta_in))*d_ris/lambda)*pi*2*d_ris*d_ris/lambda/lambda;
                fvh(i,j)=1j*((1+R_ideal(i,j))-(1-R_ideal(i,j))*cosd(theta_out)*cosd(theta_in))*sind(phi_out-phi_in)*sinc((sind(phi_out)*sind(theta_out)+sind(phi_in)*sind(theta_in))*d_ris/lambda)*sinc((cosd(phi_out)*sind(theta_out)+cosd(phi_in)*sind(theta_in))*d_ris/lambda)*pi*2*d_ris*d_ris/lambda/lambda;
                Fhh(t) = Fhh(t)+fhh(i,j)*exp(2j*pi/lambda*(dx(i,j)*(r_in(1)+r_out(1))+dy(i,j)*(r_in(2)+r_out(2))));
                Fvh(t) = Fvh(t)+fvh(i,j)*exp(2j*pi/lambda*(dx(i,j)*(r_in(1)+r_out(1))+dy(i,j)*(r_in(2)+r_out(2))));


                fvv(i,j)=1j*((1+R_ideal(i,j))*cosd(theta_in)-(1-R_ideal(i,j))*cosd(theta_out))*cosd(phi_out-phi_in)*sinc((sind(phi_out)*sind(theta_out)+sind(phi_in)*sind(theta_in))*d_ris/lambda)*sinc((cosd(phi_out)*sind(theta_out)+cosd(phi_in)*sind(theta_in))*d_ris/lambda)*pi*2*d_ris*d_ris/lambda/lambda;
                fhv(i,j)=-1j*((1+R_ideal(i,j))*cosd(theta_out)*cosd(theta_in)-(1-R_ideal(i,j)))*sind(phi_out-phi_in)*sinc((sind(phi_out)*sind(theta_out)+sind(phi_in)*sind(theta_in))*d_ris/lambda)*sinc((cosd(phi_out)*sind(theta_out)+cosd(phi_in)*sind(theta_in))*d_ris/lambda)*pi*2*d_ris*d_ris/lambda/lambda;
                Fvv(t) = Fvv(t)+fvv(i,j)*exp(2j*pi/lambda*(dx(i,j)*(r_in(1)+r_out(1))+dy(i,j)*(r_in(2)+r_out(2))));
                Fhv(t) = Fhv(t)+fhv(i,j)*exp(2j*pi/lambda*(dx(i,j)*(r_in(1)+r_out(1))+dy(i,j)*(r_in(2)+r_out(2))));
            end
        end

        % GainDM_GM(t)=abs(h_vh*Fvh(t)+h_hv*Fhv(t)+h_vv*Fvv(t)+h_hh*Fhh(t))/4;
        normal_gain(t)=abs(max(max(h_vh*fvh+h_hv*fhv+h_vv*fvv+h_hh*fhh)));
    end
    GainDM_GM=abs(h_vh*Fvh+h_hv*Fhv+h_vv*Fvv+h_hh*Fhh)/(pi*4*2*d_ris*d_ris/lambda/lambda);

    plot(theta_out_range,20*log10(GainDM_GM),'DisplayName',[tag ', f=',num2str(f/1e9),'GHz'],LineStyle='-',LineWidth=1,Color=colorset(f_idx,:));

end
grid on
xlabel('\theta_{out} (°)');
ylabel('Gain (dB)');
lines=findobj(gca,'Type','line');
lines=flipud(lines);
legend(lines,{lines.DisplayName},'Location','SouthEast');



% figure
hold on
tag='DM\_PA';
colorset=[[0.74 0.12 0.12];[0.12 0.27 0.87];[0.32 0.45 0.12]];
for f_idx = 1:length(freq_range)
    f = freq_range(f_idx);
    lambda = 3e8/f;
    Fvv=zeros(1,length(theta_out_range));
    Fvh=zeros(1,length(theta_out_range));
    Fhv=zeros(1,length(theta_out_range));
    Fhh=zeros(1,length(theta_out_range));
    normal_gain=zeros(1,length(theta_out_range));
    [x, y] = meshgrid(0:ris_size-1, 0:ris_size-1);
    dx = x * d; dy = y * d;
    current_phase = 2*pi/lambda * (dx*(r_in(1)+r_target(1)) + dy*(r_in(2)+r_target(2)));
    sigpath= sum(exp(1j * current_phase(:)));
    for t = 1:length(theta_out_range)
        theta_out = theta_out_range(t);
        r_out = [sind(theta_out) * cosd(phi_out), sind(theta_out) * sind(phi_out), cosd(theta_out)];

        fvv=zeros(ris_size,ris_size);
        fhh=zeros(ris_size,ris_size);
        fhv=zeros(ris_size,ris_size);
        fvh=zeros(ris_size,ris_size);

        R_real=zeros(ris_size,ris_size);
        R_ideal = zeros(ris_size,ris_size);
        for i = 1:ris_size
            for j = 1:ris_size
                %%%%%%%%%%%%%DM_PA%%%%%%%%%%%%%
                [theta_xy]= count_theta_xy(theta_in,theta_target,phi_target-phi_in,angle(CB)+angle(sigpath)-2*pi/lambda*(dx(i,j)*(r_in(1)+r_target(1))+dy(i,j)*(r_in(2)+r_target(2))),h_vv,h_vh,h_hv,h_hh);
                R_ideal(i,j) = exp(1j*theta_xy);


                fhh(i,j)=1j*((1+R_ideal(i,j))*cosd(theta_out)-(1-R_ideal(i,j))*cosd(theta_in))*cosd(phi_out-phi_in)*sinc((sind(phi_out)*sind(theta_out)+sind(phi_in)*sind(theta_in))*d_ris/lambda)*sinc((cosd(phi_out)*sind(theta_out)+cosd(phi_in)*sind(theta_in))*d_ris/lambda)*pi*2*d_ris*d_ris/lambda/lambda;
                fvh(i,j)=1j*((1+R_ideal(i,j))-(1-R_ideal(i,j))*cosd(theta_out)*cosd(theta_in))*sind(phi_out-phi_in)*sinc((sind(phi_out)*sind(theta_out)+sind(phi_in)*sind(theta_in))*d_ris/lambda)*sinc((cosd(phi_out)*sind(theta_out)+cosd(phi_in)*sind(theta_in))*d_ris/lambda)*pi*2*d_ris*d_ris/lambda/lambda;
                Fhh(t) = Fhh(t)+fhh(i,j)*exp(2j*pi/lambda*(dx(i,j)*(r_in(1)+r_out(1))+dy(i,j)*(r_in(2)+r_out(2))));
                Fvh(t) = Fvh(t)+fvh(i,j)*exp(2j*pi/lambda*(dx(i,j)*(r_in(1)+r_out(1))+dy(i,j)*(r_in(2)+r_out(2))));


                fvv(i,j)=1j*((1+R_ideal(i,j))*cosd(theta_in)-(1-R_ideal(i,j))*cosd(theta_out))*cosd(phi_out-phi_in)*sinc((sind(phi_out)*sind(theta_out)+sind(phi_in)*sind(theta_in))*d_ris/lambda)*sinc((cosd(phi_out)*sind(theta_out)+cosd(phi_in)*sind(theta_in))*d_ris/lambda)*pi*2*d_ris*d_ris/lambda/lambda;
                fhv(i,j)=-1j*((1+R_ideal(i,j))*cosd(theta_out)*cosd(theta_in)-(1-R_ideal(i,j)))*sind(phi_out-phi_in)*sinc((sind(phi_out)*sind(theta_out)+sind(phi_in)*sind(theta_in))*d_ris/lambda)*sinc((cosd(phi_out)*sind(theta_out)+cosd(phi_in)*sind(theta_in))*d_ris/lambda)*pi*2*d_ris*d_ris/lambda/lambda;
                Fvv(t) = Fvv(t)+fvv(i,j)*exp(2j*pi/lambda*(dx(i,j)*(r_in(1)+r_out(1))+dy(i,j)*(r_in(2)+r_out(2))));
                Fhv(t) = Fhv(t)+fhv(i,j)*exp(2j*pi/lambda*(dx(i,j)*(r_in(1)+r_out(1))+dy(i,j)*(r_in(2)+r_out(2))));
            end
        end

        % GainDM_PA(t)=abs(h_vh*Fvh(t)+h_hv*Fhv(t)+h_vv*Fvv(t)+h_hh*Fhh(t))/4;
        normal_gain(t)=abs(max(max(h_vh*fvh+h_hv*fhv+h_vv*fvv+h_hh*fhh)));
    end
    GainDM_PA=abs(h_vh*Fvh+h_hv*Fhv+h_vv*Fvv+h_hh*Fhh)/(pi*4*2*d_ris*d_ris/lambda/lambda);
    plot(theta_out_range,20*log10(GainDM_PA),'DisplayName',[tag,', f=',num2str(f/1e9),'GHz'],LineStyle='--',LineWidth=1,Color=colorset(f_idx,:));

end
grid on
xlabel('\theta_{out} (°)');
ylabel('Gain (dB)');
lines=findobj(gca,'Type','line');
lines=flipud(lines);
legend(lines,{lines.DisplayName},'Location','SouthEast');




