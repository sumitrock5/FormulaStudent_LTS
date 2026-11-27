function Path = preprocessTrack(Track)
    
    % path discretization parameters
    s_window = 25; % moving average window
    ds = 0.1;
    
%     fun_br = @(s) [interp1(Track.br_s, Track.br(1,:), s, 'spline');
%                    interp1(Track.br_s, Track.br(2,:), s, 'spline')];
% 
%     fun_bl = @(s) [interp1(Track.bl_s, Track.bl(1,:), s, 'spline');
%                    interp1(Track.bl_s, Track.bl(2,:), s, 'spline')];
    
    fun_cline = @(s) [interp1(Track.c_s, Track.centerline(1,:), s, 'spline');
                   interp1(Track.c_s, Track.centerline(2,:), s, 'spline')];
               
    Track.ftheta = @(s) [interp1(Track.c_s, Track.theta(1,:), s, 'spline')];
    Track.fK = @(s) [interp1(Track.c_s, Track.K(1,:), s, 'spline')];
    
%     arc_s_br = 0:ds:double(int32(Track.br_s(end)));
    arc_s = 0:ds:double(int32(Track.c_s(end)));
%     arc_s_bl = 0:ds:double(int32(Track.bl_s(end)));
    cline=fun_cline(arc_s);
    theta = Track.ftheta(arc_s);
    
    theta = movingAverage(theta, int32(s_window/ds));

    [wr,wl]=boundaries(cline(1,:),cline(2,:),Track.br,Track.bl);
    wr=-wr';
    wl=wl';
    wr = movingAverage(wr, int32(s_window/ds));
    wl = movingAverage(wl, int32(s_window/ds));

    br_avg = zeros(size(cline));
    bl_avg = zeros(size(cline));
    for i = 1:length(cline)
        br_avg(1:2,i) = cline(1:2,i) + [wr(i)*sin(theta(i)); wr(i)*cos(theta(i))];
        bl_avg(1:2,i) = cline(1:2,i) + [wl(i)*sin(theta(i)); wl(i)*cos(theta(i))];
    end
    
    % update left and right boundaries
    br = br_avg;
    bl = bl_avg;
    clear br_avg bl_avg

    % curvature 
    K = zeros(size(arc_s));
    for i = 2:length(arc_s)-1
        K(i) = (theta(i+1)-theta(i-1))/(arc_s(i+1)-arc_s(i-1));
    end
    K(1) = K(2);
    K(end) = K(end-1);

    
    % save data
    Path.arc_s = arc_s;
    Path.cline = cline;
    Path.theta = theta;
    Path.K = K;
    Path.br = br;
    Path.bl = bl;
    Path.wr = wr;
    Path.wl = wl;
    Path.center = @(s) [interp1(Path.arc_s, Path.cline(1,:), s, 'spline');
                        interp1(Path.arc_s, Path.cline(2,:), s, 'spline')];
    Path.func_br = @(s) [interp1(Path.arc_s, Path.br(1,:), s, 'spline');
                         interp1(Path.arc_s, Path.br(2,:), s, 'spline')];
    Path.func_bl = @(s) [interp1(Path.arc_s, Path.bl(1,:), s, 'spline');
                         interp1(Path.arc_s, Path.bl(2,:), s, 'spline')];
    Path.func_wr = @(s) interp1(Path.arc_s, Path.wr, s, 'spline');
    Path.func_wl = @(s) interp1(Path.arc_s, Path.wl, s, 'spline');
    Path.func_theta = @(s) interp1(Path.arc_s, Path.theta, s, 'spline');
    Path.func_K = @(s) interp1(Path.arc_s, Path.K, s, 'spline');
    
    
    

    figure
    plot(br(1,:), br(2,:), 'r.', ...
         bl(1,:), bl(2,:), 'r.', ...
         cline(1,:), cline(2,:), 'b.', ...
         'MarkerSize', 0.1)
    axis equal
    xlabel('$X$ [m]', 'interpreter', 'latex')
    ylabel('$Y$ [m]', 'interpreter', 'latex')

    figure
    subplot(3,1,1)
    plot(arc_s, wr, 'b', ...
         arc_s, wl, 'b', ...
         'LineWidth', 1.5)
    xlim([-inf inf])
    xlabel('$s$ [m]', 'interpreter', 'latex')
    ylabel('$w$ [m]', 'interpreter', 'latex')
    subplot(3,1,2)
    plot(arc_s, Track.ftheta(arc_s), 'k', ...
         arc_s, theta, 'r', ...
         'LineWidth', 1.5)
    xlim([-inf inf])
    xlabel('$s$ [m]', 'interpreter', 'latex')
    ylabel('$\theta$ [m]', 'interpreter', 'latex')
    subplot(3,1,3)
    plot(arc_s, Track.fK(arc_s), 'k', ...
         arc_s, K, 'r', ...
         'LineWidth', 1.5)
    xlim([-inf inf])
    xlabel('$s$ [m]', 'interpreter', 'latex')
    ylabel('$K$ [m]', 'interpreter', 'latex')
    reset(figure)
end
