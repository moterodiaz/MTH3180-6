function animate_string(t,V,p,filename,writer,mode_number,omega)
%ANIMATE_STRING  Two-subplot high-quality animation of the vibrating string.
%   Top subplot: simulated string (left fixed, n masses, right driven endpoint).
%   Bottom subplot: static predicted mode shape over [0, L], with endpoint
%                   markers updated each frame (U_0 at (0,0), U_f at (L, uf(t))).
%
%   Figure is 1920x1280 px, axis equal, static limits, LaTeX text.
%   Writes filename frames and an MPEG-4 video. If writer is omitted, creates
%   one and closes it on exit. The PNG at the max-energy frame is written only
%   when mode_number is provided.

if nargin < 6
    mode_number = [];
end
if nargin < 7
    omega = [];
end
if nargin < 5 || isempty(writer)
    writer = VideoWriter(filename,'MPEG-4');
    writer.FrameRate = 30;
    writer.Quality = 100;
    open(writer);
    video_cleanup = onCleanup(@() close(writer));
end

fig = figure('Units','pixels','Position',[50 50 1920 1280], ...
    'Color','w','Visible','off','MenuBar','none','ToolBar','none');
fig_cleanup = onCleanup(@() close(fig));
set(fig,'PaperPositionMode','auto','InvertHardcopy','off');

% ---- Layout (pixel-sized figure, no invisible borders) -------------------
if isempty(mode_number)
    heading = sprintf('Vibrating string: $n=%d$ masses',p.n);
else
    heading = sprintf('Vibrating string: $n=%d$ (-), mode %d (-)',p.n,mode_number);
end
if isempty(omega)
    subheading = 'Prescribed right-end motion; fixed left endpoint';
else
    subheading = sprintf('$u_f(t)=A\\cos(\\omega t),\\quad \\omega=%.4f$ rad/s, $A=%.4f$ m', ...
        omega,p.Uf_func(0));
end

annotation(fig,'textbox',[0.06 0.945 0.88 0.035],'String',heading, ...
    'Interpreter','latex','FontSize',26,'EdgeColor','none','HorizontalAlignment','center');
annotation(fig,'textbox',[0.06 0.905 0.88 0.03],'String',subheading, ...
    'Interpreter','latex','FontSize',20,'EdgeColor','none','HorizontalAlignment','center');
annotation(fig,'textbox',[0.06 0.872 0.88 0.03], ...
    'String',sprintf('$M=%.1f$ kg, $T_f=%.1f$ N, $L=%.1f$ m, $c=%.3f$ N s',p.M,p.Tf,p.L,p.c), ...
    'Interpreter','latex','FontSize',17,'EdgeColor','none','HorizontalAlignment','center');

% ---- Top axes: simulated string ------------------------------------------
ax = axes(fig,'Position',[0.085 0.54 0.84 0.29], ...
    'TickLabelInterpreter','latex','FontSize',17,'LineWidth',1.2);
hold(ax,'on');
x = linspace(0,p.L,p.n+2);
plot(ax,[0 p.L],[0 0],'--','Color',[0.78 0.81 0.84],'HandleVisibility','off');
line_plot = plot(ax,x,zeros(size(x)),'-','Color',[0.12 0.32 0.52],'LineWidth',3);
mass_plot = plot(ax,x(2:end-1),zeros(1,p.n),'o','MarkerSize',13, ...
    'MarkerFaceColor',[0.10 0.55 0.68],'MarkerEdgeColor',[0.07 0.24 0.34],'LineWidth',1.4);
fixed_plot = plot(ax,0,0,'s','MarkerSize',13,'MarkerFaceColor',[0.25 0.28 0.32], ...
    'MarkerEdgeColor',[0.25 0.28 0.32]);
driven_plot = plot(ax,p.L,0,'d','MarkerSize',14,'MarkerFaceColor',[0.91 0.46 0.14], ...
    'MarkerEdgeColor',[0.7 0.28 0.08]);
axis(ax,'equal');
xlim(ax,[-0.06 1.06]*p.L);
ylim(ax,[-0.17 0.17]*p.L);
set(ax,'XLimMode','manual','YLimMode','manual','DataAspectRatioMode','manual');
grid(ax,'on');
ax.GridAlpha = 0.12;
xlabel(ax,'Horizontal position, $x$ (m)','Interpreter','latex','FontSize',19);
ylabel(ax,'Displacement, $u$ (m)','Interpreter','latex','FontSize',19);
legend(ax,[line_plot mass_plot fixed_plot driven_plot], ...
    {'String','Masses','Fixed endpoint','Driven endpoint'}, ...
    'Interpreter','latex','Orientation','horizontal','Location','northwest', ...
    'FontSize',13,'Box','off');
title(ax,'Simulated vibrating string','Interpreter','latex','FontSize',22);

% ---- Bottom axes: predicted mode shape ------------------------------------
ax2 = axes(fig,'Position',[0.085 0.13 0.84 0.29], ...
    'TickLabelInterpreter','latex','FontSize',16,'LineWidth',1.2);
hold(ax2,'on');
x2 = linspace(0,p.L,p.n+2);
if isfield(p,'q')
    shape = p.q(:);
elseif ~isempty(mode_number)
    [M_mat,K_mat] = construct_2nd_order_matrices(p);
    [Q,D] = eig(K_mat,M_mat);
    [~,order] = sort(diag(D));
    shape = Q(:,order(mode_number));
    shape = 0.02*shape/max(abs(shape));
else
    % The general template supports arbitrary forcing without modal analysis.
    shape = [];
end
mode_y = [0; shape; 0];
if isempty(shape)
    x2 = [0 p.L];
end
line_mode = plot(ax2,x2,mode_y,'-','Color',[0.42 0.23 0.58],'LineWidth',3);
fixed2_plot = plot(ax2,0,0,'s','MarkerSize',12,'MarkerFaceColor',[0.25 0.28 0.32], ...
    'MarkerEdgeColor',[0.25 0.28 0.32]);
driven2_plot = plot(ax2,p.L,0,'d','MarkerSize',13,'MarkerFaceColor',[0.91 0.46 0.14], ...
    'MarkerEdgeColor',[0.7 0.28 0.08]);
axis(ax2,'equal');
xlim(ax2,[-0.06 1.06]*p.L);
ylim(ax2,[-0.17 0.17]*p.L);
set(ax2,'XLimMode','manual','YLimMode','manual','DataAspectRatioMode','manual');
grid(ax2,'on');
ax2.GridAlpha = 0.12;
xlabel(ax2,'Horizontal position, $x$ (m)','Interpreter','latex','FontSize',17);
ylabel(ax2,'Predicted $q_j$ (m)','Interpreter','latex','FontSize',17);
title(ax2,'Predicted mode shape (static)','Interpreter','latex','FontSize',19);
if isempty(shape)
    title(ax2,'Endpoint reference (no mode selected)','Interpreter','latex','FontSize',19);
end
legend(ax2,[line_mode fixed2_plot driven2_plot], ...
    {'Predicted mode','Fixed endpoint','Driven endpoint'}, ...
    'Interpreter','latex','Orientation','horizontal','Location','northwest', ...
    'FontSize',13,'Box','off');

% ---- Clock and footer ------------------------------------------------------
clock_label = annotation(fig,'textbox',[0.58 0.855 0.34 0.03],'String','', ...
    'Interpreter','latex','FontSize',17,'EdgeColor','none','HorizontalAlignment','center');
if ~isempty(mode_number)
    annotation(fig,'textbox',[0.06 0.035 0.88 0.035], ...
        'String','Resonant response from rest; small nonzero damping; fixed axes.', ...
        'Interpreter','latex','FontSize',15,'EdgeColor','none','HorizontalAlignment','center');
end

frame_times = (t(1):1/writer.FrameRate:t(end)-0.5/writer.FrameRate)';
states = interp1(t,V(:,1:p.n),frame_times);
velocities = interp1(t,V(:,p.n+1:2*p.n),frame_times);
uf_samples = arrayfun(p.Uf_func,frame_times);
segments = diff([zeros(size(frame_times)) states uf_samples],1,2);
energy = 0.5*(p.M/p.n)*sum(velocities.^2,2) + ...
    0.5*(p.Tf/p.dx)*sum(segments.^2,2);
[~,preview_index] = max(energy);
assert(max(abs([states uf_samples]),[],'all') < 0.17*p.L, ...
    'Displacements exceed the fixed display limits.');
for i = 1:numel(frame_times)
    uf = p.Uf_func(frame_times(i));
    line_plot.YData = [0 states(i,:) uf];
    mass_plot.YData = states(i,:);
    driven_plot.YData = uf;
    driven2_plot.YData = uf;
    clock_label.String = sprintf('$t=%.2f$ s',frame_times(i));
    drawnow;
    % Off-screen rendering avoids screen-size clipping and Retina scaling.
    frame = struct('cdata',print(fig,'-RGBImage','-r0'),'colormap',[]);
    if i == 1
        assert(size(frame.cdata,2) >= 1920 && size(frame.cdata,1) >= 1280, ...
            'Video frame is smaller than 1920x1280 pixels.');
    end
    assert(isequal(ax.XLim,[-0.06 1.06]*p.L) && isequal(ax.YLim,[-0.17 0.17]*p.L));
    assert(isequal(ax.DataAspectRatio,[1 1 1]));
    assert(isequal(ax2.XLim,[-0.06 1.06]*p.L) && isequal(ax2.YLim,[-0.17 0.17]*p.L));
    assert(isequal(ax2.DataAspectRatio,[1 1 1]));
    if i == preview_index && ~isempty(mode_number)
        [folder,stem] = fileparts(filename);
        imwrite(frame.cdata,fullfile(folder,[stem '.png']));
    end
    writeVideo(writer,frame);
end
end
