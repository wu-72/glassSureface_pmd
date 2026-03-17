function [wrap_ccd_h_64,wrap_ccd_h_63,wrap_ccd_h_56,wrap_ccd_v_64,wrap_ccd_v_63,wrap_ccd_v_56] = ...
    wrap_4step_3frequency(Img_ccd_h_64, Img_ccd_h_63, Img_ccd_h_56, Img_ccd_v_64, Img_ccd_v_63, Img_ccd_v_56)
% 用于三频相移的四步相移解包裹

wrap_ccd_h_64=wrap_4step(Img_ccd_h_64);
wrap_ccd_h_63=wrap_4step(Img_ccd_h_63);
wrap_ccd_h_56=wrap_4step(Img_ccd_h_56);
wrap_ccd_v_64=wrap_4step(Img_ccd_v_64);
wrap_ccd_v_63=wrap_4step(Img_ccd_v_63);
wrap_ccd_v_56=wrap_4step(Img_ccd_v_56);

% figure
% imagesc(wrap_ccd_h_56)
% colormap(gray);
% figure
% imagesc(wrap_ccd_h_63)
% colormap(gray);
% figure
% imagesc(wrap_ccd_h_64)
% colormap(gray);
% figure
% imagesc(wrap_ccd_v_56)
% colormap(gray);
% figure
% imagesc(wrap_ccd_v_63)
% colormap(gray);
% figure
% imagesc(wrap_ccd_v_64)
% colormap(gray);

end