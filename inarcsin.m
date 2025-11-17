theta_in=45; 
theta_out_range = linspace(0, 90, 181); 
delta_phi_range=linspace(0, 180, 181); 
% 
% kappa=10^(normrnd(7,3)/10);
% % phi_vv=2*pi*rand()-pi;
% % phi_vh=2*pi*rand()-pi;
% % phi_hv=2*pi*rand()-pi;
% % phi_hh=2*pi*rand()-pi;
% 
% % phi_vv=0;
% % phi_vh=0;
% % phi_hv=0;
% % phi_hh=0;
% 
% a_vv=abs(randn());
% a_vh=abs(randn());
% a_hv=abs(randn());
% a_hh=abs(randn());

% a_vv=1;
% a_vh=1;
% a_hv=1;
% a_hh=1;

% h_vv=exp(1j*phi_vv);
% h_vh=sqrt(1/kappa)*exp(1j*phi_vh);
% h_hv=sqrt(1/kappa)*exp(1j*phi_hv);
% h_hh=exp(1j*phi_hh);
% 
% h_vv=a_vv*exp(1j*phi_vv);
% h_vh=a_vh*exp(1j*phi_vh);
% h_hv=a_hv*exp(1j*phi_hv);
% h_hh=a_hh*exp(1j*phi_hh);
% % 
% h_vv=1;
% h_vh=1;
% h_hv=1;
% h_hh=1;

% h_hh =   -0.194959346686039 - 1.391340662785910i;
% h_hv =  -0.047498155885463 + 0.142079490288058i;
% h_vh =  0.912264307510114 - 0.118022361248357i;
% h_vv =  0.002811890711059 + 0.000494032442988i;



func=zeros(length(delta_phi_range),length(theta_out_range));
for n=1:length(theta_out_range)
    for m=1:length(delta_phi_range)
        theta_out=theta_out_range(n);
        delta_phi=delta_phi_range(m);
        func(m,n)=((h_vv-h_hh)*(cosd(theta_in)-cosd(theta_out))*cosd(delta_phi)+(h_hv+h_vh)*(1-cosd(theta_in)*cosd(theta_out))*sind(delta_phi))/((h_vv+h_hh)*(cosd(theta_out)+cosd(theta_in))*cosd(delta_phi)+(h_vh-h_hv)*(1+cosd(theta_in)*cosd(theta_out))*sind(delta_phi));
    end
end





figure;
surf(theta_out_range,delta_phi_range,real(func));
shading interp
colormap jet
colorbar
clim([-1 1]);
ylabel('delta_phi');
xlabel('theta_out')

% xl=strings(1,length(delta_phi_range));
% yl=strings(length(theta_out_range),1);
% xidx=1:10:length(delta_phi_range);
% yidx=1:10:length(theta_out_range);
% xl(xidx)=string(round(delta_phi_range(xidx),2));
% yl(yidx)=string(round(theta_out_range(yidx),2));
% colorlimits=[-1,1];
% figure;
% hm=heatmap(real(func),'ColorLimits',colorlimits);
% hm.GridVisible='off';
% hm.Colormap=jet;
% hm.XLabel='delta_phi';
% hm.YLabel='theta_out';
% hm.XDisplayLabels=xl;
% hm.YDisplayLabels=yl;


figure;
surf(theta_out_range,delta_phi_range,imag(func));
shading interp
colormap jet
colorbar
clim([-1 1]);
ylabel('delta_phi');
xlabel('theta_out')

% xl=strings(1,length(delta_phi_range));
% yl=strings(length(theta_out_range),1);
% xidx=1:10:length(delta_phi_range);
% yidx=1:10:length(theta_out_range);
% xl(xidx)=string(round(delta_phi_range(xidx),2));
% yl(yidx)=string(round(theta_out_range(yidx),2));
% colorlimits=[-1,1];
% figure;
% hm=heatmap(imag(func),'ColorLimits',colorlimits);
% hm.GridVisible='off';
% hm.Colormap=jet;
% hm.XLabel='delta_phi';
% hm.YLabel='theta_out';
% hm.XDisplayLabels=xl;
% hm.YDisplayLabels=yl;
% 
% 

