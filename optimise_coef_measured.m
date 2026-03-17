%优化COEF_measured，使得配准正确,注意：当曲面移动了之后，采样点也要跟着动，否则，采样点范围将超出可信曲面范围!

function [RMS, PV,outRes] = optimise_coef_measured(COEF_measured,COEF_True,measured_points_intersection, r, showpic)
    COEF_True(1:3) = 0;
    COEF_measured(1:3) = 0;
    COEF_measured_ano = COEF_measured(4:end);
    % 优化参数的初始猜测：[1,2,3]
    init_params = [0;0;0];
    % 使用fminunc进行优化
    options = optimoptions('fminunc', 'Algorithm', 'quasi-newton', 'Display', 'None');
    optimized_params = fminunc(@(COEF_measured_three) objective_function(COEF_measured_three, COEF_measured_ano, COEF_True, measured_points_intersection), init_params, options);
    % 计算优化结果
    [RMS, PV] = get_results(optimized_params,COEF_measured_ano,COEF_True,measured_points_intersection);

    function loss = objective_function(COEF_measured_first3,COEF_measured_another, COEF_True, measured_points_intersection)
        COEF_meas = [COEF_measured_first3; COEF_measured_another];
        % 计算采样曲面
        real_zerSurf_remove3 = ZernikeSurface(measured_points_intersection(:,1),measured_points_intersection(:,2), COEF_True(1:36),r);% 测量数据拟合zernike曲面
        measured_zerSurf_remove3 = ZernikeSurface(measured_points_intersection(:,1),measured_points_intersection(:,2), COEF_meas(1:36),r);% 真实数据拟合zernike曲面    
        % 计算rmsv
        outRes = real_zerSurf_remove3 - measured_zerSurf_remove3;
        outRes(isnan(outRes)) = [];
        loss = rms(outRes);
    end

    function [RMS, PV] = get_results(optresults,COEF_measured_ano,COEF_True,measured_points_intersection)
        COEF_meas = [optresults; COEF_measured_ano];
        [real_zerSurf_remove3,idx] = ZernikeSurface(measured_points_intersection(:,1),measured_points_intersection(:,2), COEF_True(1:36),r);% 测量数据拟合zernike曲面
        [measured_zerSurf_remove3,idx] = ZernikeSurface(measured_points_intersection(:,1),measured_points_intersection(:,2), COEF_meas(1:36),r);% 真实数据拟合zernike曲面    
        outRes = real_zerSurf_remove3 - measured_zerSurf_remove3;
        outRes(isnan(outRes)) = [];
        RMS = rms(outRes);
        PV = max(outRes) - min(outRes);
        if showpic
            figure;hold on;
                scatter3(measured_points_intersection(idx,1),measured_points_intersection(idx,2),measured_zerSurf_remove3,"r.");
                xlabel('X');ylabel('Y');zlabel('Z');colorbar;
                scatter3(measured_points_intersection(idx,1),measured_points_intersection(idx,2),real_zerSurf_remove3,"b.");
                xlabel('X');ylabel('Y');zlabel('Z');colorbar;
                legend('Measured Point Cloud','Real Point Cloud');
            figure;
                scatter3(measured_points_intersection(idx,1),measured_points_intersection(idx,2),outRes,5,outRes,'filled');
                xlabel('X');ylabel('Y');zlabel('Z');colorbar;title('Error Map')
        end
    end
end