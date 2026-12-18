close all
addpath(genpath(pwd))
data1=readtable('dates.xlsx','ReadVariableNames',1); % import dates
date1 = datetime(data1.week, 'InputFormat', 'MM-dd-yyyy');
dates_plot=date1(1:8:end,:);
load Data/pop                % load population 
pop0=pop;
load Data/hos1                % load weekly new hospitalizations, Dataset 1: by age, all risk, age categories: 0-10,10-20,,...,80-90,90+ 
load Data/hos2                % load weekly new hospitalizations, Dataset 2: medium plus high 
load Data/vac                 % load weekly vaccinations, data starts on Jan 18, 2021
load Data/sero1               % load sero data, 6 rounds
load Data/sero2
load Data/sero3
load Data/sero4
load Data/sero5
load Data/sero6 
hos1 = hos1(2:end,:);
hos2 = hos2(2:end,:);

load Output/hos_fit
load Output/hos_fit_sum
load Output/hos_fit_low
load Output/hos2_fit
load Output/hos2_fit_sum
load Output/sero_fit
load Output/sero_fit_sum
load Output/sero_fit2
load Output/sero_fit_sum2
% initializations
num_arisk =4;
num_cat =11;
num_risk=3;
num_ens=300;
num_times =96;
survey1=[1;3];                                                % identify index of surveys where data is for all risk categories
survey2=[2;4;5;6];                                           % identify index of surveys where data is for high/medium and low risk categories
tsero = [3;14;29;50;68;88];
ix_sero1 = 1:1:5;
ix_sero2 = [6,8,10,12,14]; % low risk sero data index
ix_sero3 = [7,9,11,13,15]; % high risk sero data index
% define sero data points, surveys 1-3 by age
sero_data.mean = NaN(num_cat-1,num_times);
for t=1:num_times
    for se=1:length(survey1)
        if se==1
            data_se = sero1;
        else
            data_se = sero3;
        end
        if t==tsero(survey1(se))
        sero_data.mean(:,t) = data_se.mean/100;
        end
    end
        
    for se=1:length(survey2)
              if se==1
                  data_se = sero2; 
              elseif se==2
                  data_se = sero4;
              elseif se==3
                  data_se = sero5;
              elseif se==4
                  data_se = sero6;
              end
              for c=1:5
        if t==tsero(survey2(se))
        sero_data.mean(1:5,t) = data_se.mean(1:5)/100;
        end
              end

    end
end
% define sero data surveys 2,4,5,6 by age and risk - ages 40-50, 50-60, ...80+
sero_data.mean2 = NaN(5,num_times,2);
for t=1:num_times
     for se=1:length(survey2)
              if se==1
                  data_se = sero2; 
              elseif se==2
                  data_se = sero4;
              elseif se==3
                  data_se = sero5;
              elseif se==4
                  data_se = sero6;
              end
             for c=1:5
            if t==tsero(survey2(se))
            sero_data.mean2(:,t,1) = data_se.mean(ix_sero2)/100;
            sero_data.mean2(:,t,2) = data_se.mean(ix_sero3)/100;
            end
            end

    end
end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% plot_data_fit2.m
% Same data and computations as plot_data_fit.m, but with a compact layout
% (tiledlayout, tight spacing), small fonts and a fixed figure/paper size in
% centimetres, so the result does not depend on the screen size.
% Each figure is saved to Figures/ as .pdf, .png (300 dpi) and .eps (vector).
% Requires MATLAB R2020b or later (tiledlayout legend tile, exportgraphics).
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% ---- style settings (edit here) ----
figW   = 17;     % figure width  [cm]  (about a full A4 text width)
figH5  = 21;     % figure height [cm] for 5x2 panels
figH4  = 18;     % figure height [cm] for 4x2 panels
foo    = 11;     % font size of tick labels and legend
footit = 12;     % font size of panel titles
axlw   = 0.8;    % axis line width
lw_sum = 1.2;    % line width, mean sum of unobserved updates
lw_obs = 1.0;    % line width, mean of observed update
ms_hos = 8;      % marker size, hospitalisation data
ms_sero= 12;     % marker size, sero data and observed-update points
dpi    = 300;    % PNG resolution
outdir = 'Figures';
outnames = ["fit1_compact";"fit2_compact";"fit3_compact";"fit4_compact"];
if ~exist(outdir,'dir'); mkdir(outdir); end

xlab = ["Mar 2020";"July 2020";"Dec 2020";"July 2021";"Dec 2021"];
xtix=[date1(1);date1(19);date1(41);date1(71);date1(93)];
gr=[0.85,0.85,0.85];
col1=rgb('RoyalBlue');
col2=rgb('DarkMagenta');
col3=rgb('Green');
labels = {' 95% CrI sum of unobserved updates','Mean sum of unobserved updates','Mean of observed update','Data'};
fmt = @(ax) set(ax,'FontSize',foo,'LineWidth',axlw,'Box','on','TickDir','in', ...
    'XTick',xtix,'XTickLabel',xlab,'TitleFontWeight','bold','TitleFontSizeMultiplier',footit/foo);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Figure 1: plot fit to hospitalization data hos1  (Figure S8)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
xtitle = ["Age [0-10)";"Age [10,20)";"Age [20,30)";"Age [30,40)";"Age [40-50)";"Age [50,60)";"Age [60,70)";"Age [70,80)";"Age [80,90)";"Age 90+"];
fig1 = make_fig(1,figW,figH5);
tl = tiledlayout(fig1,5,2,'TileSpacing','compact','Padding','compact');
for c=1:num_cat-1
   ax = nexttile(tl); hold(ax,'on');
   post = squeeze(hos_fit(c,:,:));
   mean1=mean(post,1);
   ci= quantile(post, [.025 .975]);
   xx=[date1' fliplr(date1')];
   yy=[ci(1,:) fliplr(ci(2,:))];
   patch(ax,xx,yy,gr,'EdgeColor',gr,'Linewidth',0.5);
   post2 = squeeze(hos_fit_sum(c,:,:));
   mean2=mean(post2,1);
   ci= quantile(post2, [.025 .975]);
   yy=[ci(1,:) fliplr(ci(2,:))];
   h1=patch(ax,xx,yy,gr,'EdgeColor',gr,'Linewidth',0.5);
   h2=plot(ax,date1,mean2(1,:),'LineWidth',lw_sum,'color', col3); % mean fit from sum of unobserved updates
   h3=plot(ax,date1,mean1(1,:),'LineWidth',lw_obs,'color', col1); % mean fit from observed updates
   h4=plot(ax,date1,hos1(:,c),'.','MarkerSize',ms_hos,'color', col2);
   ylim(ax,[0 1.5*max(ci(2,:),[],2)]);
   xlim(ax,[date1(1) date1(end)]);
   title(ax,xtitle(c));
   fmt(ax);
end
add_legend(tl,[h1,h2,h3,h4],labels,foo);
save_fig(fig1,fullfile(outdir,outnames(1)),dpi);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Figure 2: plot fit to hospitalization data hos2  (Figure S9)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
xtitle = ["Age [0-40) high/medium risk";"Age [0-40) low risk";" Age [40,60)  high/medium risk";" Age [40,60) low risk";"Age [60,80)  high/medium risk";"Age [60,80) low risk"; "Age 80+ high/medium risk"; "Age 80+ low risk"];
% calculate population by risk
pop_new = zeros(num_arisk,2);
pop_new(1,1) = sum(pop0(1:5,1:2),"all");
pop_new(1,2) = sum(pop0(1:5,3),"all");
pop_new(2,1) = sum(pop0(6:7,1:2),"all");
pop_new(2,2) = sum(pop0(6:7,3),"all");
pop_new(3,1) = sum(pop0(8:9,1:2),"all");
pop_new(3,2) = sum(pop0(8:9,3),"all");
pop_new(4,1) = sum(pop0(10:11,1:2),"all");
pop_new(4,2) = sum(pop0(10:11,3),"all");
pop_new=pop_new/1000;
% calculate hos2 data for low risk
hos3= zeros(num_times,num_arisk);
hos3(:,1) = (sum(hos1(:,1:4),2) -hos2(:,1))/pop_new(1,2);
hos3(:,2) = (sum(hos1(:,5:6),2) -hos2(:,2))/pop_new(2,2);
hos3(:,3) = (sum(hos1(:,7:8),2) -hos2(:,3))/pop_new(3,2);
hos3(:,4) = (sum(hos1(:,9:10),2)-hos2(:,4))/pop_new(4,2);

fig2 = make_fig(2,figW,figH4);
tl = tiledlayout(fig2,4,2,'TileSpacing','compact','Padding','compact');
for c=1:num_arisk
   ymax = max(hos2_fit(c,:,:)/pop_new(c,1),[],"all");
   % --- high/medium risk (left column)
   ax = nexttile(tl,2*(c-1)+1); hold(ax,'on');
   post = squeeze(hos2_fit(c,:,:));
   mean1=mean(post,1);
   post2 = squeeze(hos2_fit_sum(c,:,:));
   mean2=mean(post2,1);
   ci= quantile(post2, [.025 .975]);
   xx=[date1' fliplr(date1')];
   yy=[ci(1,:) fliplr(ci(2,:))]/pop_new(c,1);
   h1=patch(ax,xx,yy,gr,'EdgeColor',gr,'Linewidth',0.5);
   mean1(isnan(hos2(:,c))') = NaN;   % observed updates only occur when data available
   h2=plot(ax,date1,mean2(1,:)/pop_new(c,1),'LineWidth',lw_sum,'color', col3);
   h3=plot(ax,date1,mean1(1,:)/pop_new(c,1),'LineWidth',lw_obs,'color', col1);
   h4=plot(ax,date1,hos2(:,c)/pop_new(c,1),'.','MarkerSize',ms_hos,'color', col2);
   ylim(ax,[0 ymax]);
   xlim(ax,[date1(1) date1(end)+3]);
   title(ax,xtitle(2*c-1));
   fmt(ax);
   % --- low risk (right column)
   ax = nexttile(tl,2*c); hold(ax,'on');
   post2 = squeeze(hos_fit_low(c,:,:));
   mean2=mean(post2,1);
   ci= quantile(post2, [.025 .975]);
   yy=[ci(1,:) fliplr(ci(2,:))]/pop_new(c,2);
   patch(ax,xx,yy,gr,'EdgeColor',gr,'Linewidth',0.5);
   plot(ax,date1,mean2(1,:)/pop_new(c,2),'LineWidth',lw_sum,'color', col3);
   plot(ax,date1,hos3(:,c),'.','MarkerSize',ms_hos,'color', col2);
   ylim(ax,[0 ymax]);
   xlim(ax,[date1(1) date1(end)+3]);
   title(ax,xtitle(2*c));
   fmt(ax);
end
add_legend(tl,[h1,h2,h3,h4],labels,foo);
save_fig(fig2,fullfile(outdir,outnames(2)),dpi);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Figure 3: plot fit to sero surveys 1 and 3  (Figure S10)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
xtitle = ["Age [0-5)";"Age [5,10)";"Age [10,20)";"Age [20,30)";"Age [30,40)";"Age [40-50)";"Age [50,60)";"Age [60,70)";"Age [70,80)";"Age 80+"];
fig3 = make_fig(3,figW,figH5);
tl = tiledlayout(fig3,5,2,'TileSpacing','compact','Padding','compact');
for c=1:num_cat-1
   ax = nexttile(tl); hold(ax,'on');
   post2 = squeeze(sero_fit_sum(c,:,:));
   mean2=mean(post2,1);
   ci= quantile(post2, [.025 .975]);
   xx=[date1' fliplr(date1')];
   yy=[ci(1,:) fliplr(ci(2,:))];
   h1=patch(ax,xx,yy,gr,'EdgeColor',gr,'Linewidth',0.5);
   post = squeeze(sero_fit(c,:,:));
   mean1=mean(post,1);
   h2=plot(ax,date1,mean2(1,:),'LineWidth',lw_sum,'color', col3);
   h3=plot(ax,date1,mean1(1,:),'.','MarkerSize',ms_sero,'color', col1);
   h4=plot(ax,date1,sero_data.mean(c,:),'.','MarkerSize',ms_sero,'color', col2);
   xlim(ax,[date1(1) date1(end)+3]);
   title(ax,xtitle(c));
   fmt(ax);
end
add_legend(tl,[h1,h2,h3,h4],labels,foo);
save_fig(fig3,fullfile(outdir,outnames(3)),dpi);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Figure 4: plot fit to sero surveys 2,4,5,6  (Figure S11)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
xtitle = ["Age [40-50) high/medium risk ";"Age [40-50) low risk"; "Age [50,60) high/medium risk";"Age [50,60) low risk";"Age [60,70) high/medium risk";"Age [60,70) low risk"; "Age [70,80) high/medium risk";"Age [70,80) low risk";...
    "Age 80+ high/medium risk";"Age 80+ low risk"];
ix=[2;1;4;3;6;5;8;7;10;9]; % reverse order: high risk first
sero_fit3 = sero_fit2(ix,:,:,:);
sero_fit_sum3 = sero_fit_sum2(ix,:,:,:);

fig4 = make_fig(4,figW,figH5);
tl = tiledlayout(fig4,5,2,'TileSpacing','compact','Padding','compact');
for i=1:num_cat-1
   ax = nexttile(tl); hold(ax,'on');
   if mod(i,2)==1
       post2 = squeeze(sero_fit_sum3(5+round(i/2),:,:,1));
       post  = squeeze(sero_fit3(5+round(i/2),:,:,1));
       dat   = sero_data.mean2(round(i/2),:,2);
   else
       post2 = squeeze(sero_fit_sum3(5+round(i/2),:,:,2));
       post  = squeeze(sero_fit3(5+round(i/2),:,:,2));
       dat   = sero_data.mean2(round(i/2),:,1);
   end
   mean1=mean(post,1);
   mean2=mean(post2,1);
   ci= quantile(post2, [.025 .975]);
   xx=[date1' fliplr(date1')];
   yy=[ci(1,:) fliplr(ci(2,:))];
   h1=patch(ax,xx,yy,gr,'EdgeColor',gr,'Linewidth',0.5);
   h2=plot(ax,date1,mean2(1,:),'LineWidth',lw_sum,'color', col3);
   h3=plot(ax,date1,mean1(1,:),'.','MarkerSize',ms_sero,'color', col1);
   h4=plot(ax,date1,dat,'.','MarkerSize',ms_sero,'color', col2);
   xlim(ax,[date1(1) date1(end)+3]);
   title(ax,xtitle(i));
   fmt(ax);
end
add_legend(tl,[h1,h2,h3,h4],labels,foo);
save_fig(fig4,fullfile(outdir,outnames(4)),dpi);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Local functions
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function fig = make_fig(n,W,H)
% Figure with a fixed physical size (cm) on screen and on paper
fig = figure(n); clf(fig);
set(fig,'Color','w','Units','centimeters','Position',[2 2 W H], ...
    'PaperUnits','centimeters','PaperSize',[W H],'PaperPosition',[0 0 W H], ...
    'PaperPositionMode','manual','Renderer','painters');
end

function add_legend(tl,h,labels,fs)
% One-row legend above all panels, in the order Data, observed, sum, CrI
lgd = legend(ancestor(h(1),'axes'),flip(h),flip(labels),'NumColumns',4,'FontSize',fs,'Orientation','horizontal');
lgd.Layout.Tile = 'north';
lgd.Box = 'on';
lgd.ItemTokenSize = [15 8];
end

function save_fig(fig,base,dpi)
% Save as vector PDF, vector EPS and 300 dpi PNG
drawnow;
exportgraphics(fig,base+".pdf",'ContentType','vector','BackgroundColor','white');
exportgraphics(fig,base+".eps",'ContentType','vector','BackgroundColor','white');
exportgraphics(fig,base+".png",'Resolution',dpi,'BackgroundColor','white');
end
