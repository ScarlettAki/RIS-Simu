function [theta_xy] = count_theta_xy(theta_in,theta_out,delta_phi,Phi,h_vv,h_vh,h_hv,h_hh)


CA=1j*((cosd(theta_in)+cosd(theta_out))*cosd(delta_phi)*(h_vv+h_hh)+(1+cosd(theta_in)*cosd(theta_out))*sind(delta_phi)*(h_vh-h_hv));
CB=1j*((cosd(theta_in)-cosd(theta_out))*cosd(delta_phi)*(h_vv-h_hh)+(1-cosd(theta_in)*cosd(theta_out))*sind(delta_phi)*(h_vh+h_hv));


Q=cos(Phi)*real(CB)+sin(Phi)*imag(CB);

if Q^2-(abs(CB)^2-abs(CA)^2)<0
    xi=angle(CB)-Phi;
    if cos(xi+acos(abs(CA)/abs(CB)))>cos(xi-acos(abs(CA)/abs(CB)))
        theta_xy=angle(CB)-angle(CA)+acos(abs(CA)/abs(CB));
    else
        theta_xy=angle(CB)-angle(CA)-acos(abs(CA)/abs(CB));
    end
else
    t=Q+sqrt(Q^2-(abs(CB)^2-abs(CA)^2));
    Z=t*exp(1j*Phi)-CB;
    theta_xy=angle(Z)-angle(CA);
end

end
