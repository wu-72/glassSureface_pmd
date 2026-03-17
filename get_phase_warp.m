%20240113, CODE: PeideYang, get phase from multifreq pictures.
% ref:demo_phase_stereo by Chenting
% Begin!-------------------------------------------------------------------
function [unwrap_h, unwrap_v] = get_phase_warp(pics_path, pics_format, fringe_freqs, n_steps, method, show_pics,tform)
    %% 读取相机图片
    [Img_ccd_h_highest, Img_ccd_h_middle, Img_ccd_h_lowest, Img_ccd_v_highest, Img_ccd_v_middle, Img_ccd_v_lowest] = ...
        Read_CCDdata_AC_YPD_warp(pics_path, fringe_freqs, n_steps, pics_format,tform);
    
    %% 四步相移解相机图片截断相位
    [wrap_ccd_h_highest,wrap_ccd_h_middle,wrap_ccd_h_lowest,wrap_ccd_v_highest,wrap_ccd_v_middle,wrap_ccd_v_lowest] = ...
        wrap_4step_3frequency(Img_ccd_h_highest, Img_ccd_h_middle, Img_ccd_h_lowest, Img_ccd_v_highest, Img_ccd_v_middle, Img_ccd_v_lowest);

    %% 相机图片相位展开
    if strcmp(method, '3frequency') 
        [unwrap_h, unwrap_v] = phase_unwrapping_3frequency(wrap_ccd_h_highest,wrap_ccd_h_middle,wrap_ccd_h_lowest,...
            wrap_ccd_v_highest,wrap_ccd_v_middle,wrap_ccd_v_lowest,fringe_freqs(3));
    elseif strcmp(method, '3frequencydiff') 
        [unwrap_h, unwrap_v] = phase_unwrapping_3frequencydiff(wrap_ccd_h_highest,wrap_ccd_h_middle,wrap_ccd_h_lowest,...
            wrap_ccd_v_highest,wrap_ccd_v_middle,wrap_ccd_v_lowest,fringe_freqs);
    else
        msgbox('不支持该解包裹方法','Notice','error');
        return;
    end
    %% 展示图片
    if show_pics
        figure;imagesc(Img_ccd_h_highest(:, :, 1)); title('测量区域'); colorbar;
        figure
        subplot(121);
        imagesc(wrap_ccd_v_highest);colormap(gray);title("最高频率条纹的截断相位v")
        subplot(122);
        imagesc(wrap_ccd_h_highest);colormap(gray);title("最高频率条纹的截断相位h")
    end
end