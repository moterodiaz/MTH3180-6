function make_traveling_pulse_video(output_dir)
%MAKE_TRAVELING_PULSE_VIDEO Render the exact traveling pulse and preview.
%   This replaces only traveling_pulse.mp4 and traveling_pulse.png in
%   OUTPUT_DIR (this file's folder by default). The bundled media was
%   rendered by render_traveling_pulse.py, not by MATLAB.
if nargin == 0
    output_dir = fileparts(mfilename('fullpath'));
end
if ~isfolder(output_dir)
    mkdir(output_dir);
end
p = traveling_pulse_parameters();
fps = 60;
duration = 8;
v = sqrt(p.T/p.mu);
arrivals = (p.L-p.x0)/v : p.L/v : duration;
width = 1920;
height = 1080;
dpi = 100;
fig = figure('Units','pixels','Position',[50 50 width height], ...
    'Color','w','Visible','off','MenuBar','none','ToolBar','none');
fig_cleanup = onCleanup(@() close(fig));
set(fig,'PaperUnits','inches','PaperPositionMode','manual', ...
    'PaperPosition',[0 0 width/dpi height/dpi],'InvertHardcopy','off');

ink = [0.11 0.17 0.24];
blue = [0.12 0.32 0.52];
orange = [0.73 0.32 0.09];
ax = axes(fig,'Position',[0.16 0.235 0.70 0.465], ...
    'TickLabelInterpreter','latex','FontSize',15,'LineWidth',1.2, ...
    'XColor',ink,'YColor',ink,'Layer','top');
hold(ax,'on');
x = linspace(0,p.L,1201);
y_limits = [-0.18 0.18];
plot(ax,[0 p.L],[0 0],'-','Color',[0.73 0.77 0.81],'HandleVisibility','off');
trajectory = plot(ax,[p.x0 p.x0],y_limits,'--','Color',orange,'LineWidth',2);
rope = plot(ax,x,zeros(size(x)),'-','Color',blue,'LineWidth',3.4);
walls = plot(ax,[0 p.L],[0 0],'s','MarkerSize',11, ...
    'MarkerFaceColor',ink,'MarkerEdgeColor',ink,'LineStyle','none');
axis(ax,'equal');
xlim(ax,[-0.07 1.07]);
ylim(ax,y_limits);
xticks(ax,0:0.2:p.L);
yticks(ax,[-0.15 -0.075 0 0.075 0.15]);
grid(ax,'on');
ax.GridAlpha = 0.13;
xlabel(ax,'Position, $x$ (m)','Interpreter','latex','FontSize',19);
ylabel(ax,'Displacement, $u$ (m)','Interpreter','latex','FontSize',19);
caption(fig,0.91,32,'Traveling pulse on a fixed-end rope',ink);
caption(fig,0.85,19,sprintf(['$u_{tt}=v^2u_{xx}$, $\\quad L=%.0f$ m, ' ...
    '$\\quad T=%.0f$ N, $\\quad \\mu=%.0f$ kg/m'],p.L,p.T,p.mu),ink);
status_label = caption(fig,0.79,19,'',ink);
key = legend(ax,[rope walls trajectory], ...
    {'Rope displacement','Fixed endpoints','Predicted pulse-center trajectory'}, ...
    'Interpreter','latex','Orientation','horizontal','Location','northoutside', ...
    'FontSize',16,'Box','off');
key_pos = key.Position;
key.Position = [(1-key_pos(3))/2 0.70 key_pos(3:4)];
ax.Position = [0.16 0.235 0.70 0.465];
caption(fig,0.118,16,['Expected wall arrivals (s): right ' ...
    times_label(arrivals(1:2:end)) ' $\quad|\quad$ left ' times_label(arrivals(2:2:end))],ink);
caption(fig,0.073,16,'The pulse deforms and inverts at each fixed end.',ink);
caption(fig,0.024,13,'Exact periodic-image solution $\cdot$ MATLAB render',ink);

writer = VideoWriter(fullfile(output_dir,'traveling_pulse.mp4'),'MPEG-4');
writer.FrameRate = fps;
writer.Quality = 100;
open(writer);
video_cleanup = onCleanup(@() close(writer));
directions = {'left','at wall','right'};
for frame_index = 0:duration*fps-1
    t = frame_index/fps;
    [u,state] = traveling_pulse(x,t,p);
    rope.YData = u;
    trajectory.XData = [state.center state.center];
    extra = '';
    if state.reflecting
        extra = '$\quad|\quad$ reflecting';
    end
    status_label.String = sprintf('$t=%.2f$ s $\\quad|\\quad$ $v=%.2f$ m/s $\\quad|\\quad$ Direction: %s%s', ...
        t,state.speed,directions{state.direction+2},extra);
    drawnow;
    rgb = print(fig,'-RGBImage',sprintf('-r%d',dpi));
    assert(isequal(size(rgb),[height width 3]),'Unexpected frame dimensions.');
    if frame_index == round(0.35*fps)
        imwrite(rgb,fullfile(output_dir,'traveling_pulse.png'));
    end
    writeVideo(writer,rgb);
end
end

function h = caption(fig, y, font_size, label, color)
h = annotation(fig,'textbox',[0.04 y 0.92 0.049],'String',label, ...
    'Interpreter','latex','HorizontalAlignment','center', ...
    'VerticalAlignment','middle','FontSize',font_size,'Color',color, ...
    'Margin',0,'EdgeColor','none');
end

function label = times_label(times)
label = strjoin(compose('%.2f',times),', ');
end
