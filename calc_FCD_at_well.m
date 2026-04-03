function [FCD] = calc_FCD_at_well(rho_coarse, rho_fine, res_data, bilinear_model)
%define rho_coarse and rho_fine for resistivity parameters using bilinear
%interpolation
index = bilinear_model(:,1:4); weights = bilinear_model(:,5:8);
res=res_data(:,3);
res(res>250)=250;

rhocm = rho_coarse(index).*weights;
rhofm= rho_fine(index).*weights;
rhoc = sum(rhocm');
rhof = sum(rhofm');

%calculate FCD
FCD = calc_FCD(res, rhoc, rhof);
end
