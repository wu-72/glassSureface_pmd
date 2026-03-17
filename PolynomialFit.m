function [fitresult, gof] = PolynomialFit(x, y, z, fit_type, show_figures)
    % 2024/1/6,Code:PeideYang,创建一个曲面拟合。
    % 要进行拟合的数据:
    %      X 输入: x
    %      Y 输入: y
    %      Z 输出: z
    % 输出:
    %      fitresult: 表示拟合的拟合对象。
    %      gof: 带有拟合优度信息的结构体。
    %
    % 另请参阅 FIT, CFIT, SFIT.
    %% Begin! 
    [xData, yData, zData] = prepareSurfaceData(x, y, z);
    
    % 设置 fittype 和选项。
    ft = fittype(fit_type);
    opts = fitoptions( 'Method', 'LinearLeastSquares');
    opts.Robust = 'Bisquare';
    
    % 对数据进行模型拟合。
    [fitresult, gof] = fit( [xData, yData], zData, ft, opts );
    if show_figures
        % 绘制数据拟合图。
        figure( 'Name', 'poly拟合结果,LinearLeastSquares,Bisquare' );
        h = plot( fitresult, [xData, yData], zData );
        legend( h, 'poly拟合结果,LinearLeastSquares,Bisquare', 'z vs. x, y', 'Location', 'NorthEast', 'Interpreter', 'none' );
        colorbar;
        % 为坐标区加标签
        xlabel( 'x', 'Interpreter', 'none' );
        ylabel( 'y', 'Interpreter', 'none' );
        zlabel( 'z', 'Interpreter', 'none' );
        grid on
        view( -92.0, 90.0 );
    end
end


