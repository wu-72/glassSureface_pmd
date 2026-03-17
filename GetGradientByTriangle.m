function [Gradient_x, Gradient_y] = GetGradientByTriangle(X_CCD,Y_CCD,Z_CCD, X_measured, Y_measured, Z_measured, X_screen, Y_screen, Z_screen)
% Last updated in 2018-08-06.
% Su, Peng, et al. "Software configurable optical test system: a computerized reverse Hartmann test." Applied Optics 49.23 (2010): 4404-4412.
    d_m2screen = sqrt((X_screen-X_measured).^2+(Y_screen-Y_measured).^2+(Z_screen-Z_measured).^2);
    d_m2camera = sqrt((X_CCD-X_measured).^2+(Y_CCD-Y_measured).^2+(Z_CCD-Z_measured).^2);
    Gradient_x = ((X_measured-X_screen)./d_m2screen+(X_measured-X_CCD)./d_m2camera)...
                                ./((Z_screen-Z_measured)./d_m2screen+(Z_CCD-Z_measured)./d_m2camera);
    Gradient_y = ((Y_measured-Y_screen)./d_m2screen+(Y_measured-Y_CCD)./d_m2camera)...
                                ./((Z_screen-Z_measured)./d_m2screen+(Z_CCD-Z_measured)./d_m2camera);
 
end