close all
load Data/pop                % load population 
pop0=pop;
load Data/vac                 % load weekly vaccinations, data starts on Jan 18, 2021
col(2,:)=rgb('Orange');
col(3,:)=rgb('LightSkyBlue');
col(1,:)=rgb('Orchid');
data1=readtable('dates2.xls','ReadVariableNames',1); % import dates
date1 = datetime(data1.obs_date, 'InputFormat', 'MM-dd-yyyy');
date1 = date1(1:size(vac,1));
xtitle = ["[0-5)";"[5,10)";"[10,20)";"[20,30)";"[30,40)";"[40-50)";"[50,60)";"[60,70)";"[70,80)";"[80,90)";"90+"];
vac1=squeeze(sum(vac(:,:,:),2));
figure(1)
set(gcf, 'Units', 'Normalized', 'OuterPosition', [0 0 1 1]);
for c=1:num_cat
subplot(6,2,c)
hold on
box on
ax = gca;
ax.LineWidth = 2;
 
 plot(date1,cumsum(vac(:,1, c)/pop0(c,1)),'LineWidth',3,'color', col(1,:)); 
 plot(date1,cumsum(vac(:,2, c)/pop0(c,2)),'LineWidth',3,'color', col(2,:)); 
  plot(date1,cumsum(vac(:,3, c)/pop0(c,3)),'LineWidth',3,'color', col(3,:)); 
     set(gca,'fontsize',20);
    title(xtitle(c));
end
lgd=legend({'High Risk','Medium Risk','Low Risk'},'Location','bestoutside');
set(lgd,'FontSize',20);
%t=sgtitle('Cumulative vaccinations per population of given age and risk','FontSize',30);
%set(t,'FontSize',30);
hold off;
vac2=squeeze(sum(vac(:,1:2,:),2));
vac1 = squeeze(sum(vac(:,3,:),2));
vac_n = zeros(size(vac1,1),num_cat-1,2);
for c=1:num_cat-1
    if c~=10
vac_n(:,c,1) = cumsum(vac1(:,c))/sum(pop0(c,3),2);
vac_n(:,c,2) = cumsum(vac2(:,c))/sum(pop0(c,1:2),2);
    else 
        vac_n(:,c,1) = (cumsum(vac1(:,c))+cumsum(vac1(:,c+1)))/sum(pop0(c,3)+pop0(c+1,3),2);
        vac_n(:,c,2) = (cumsum(vac2(:,c))+cumsum(vac2(:,c+1)))/sum(pop0(c,1:2)+pop0(c+1,1:2),2);
    end
end
%sgtitle('Vaccines per population in each age-risk group')

% plot waning
% T=size(date1,1);
% prot= zeros(num_cat,T);
% for t=1:T
% [p1,p2,tg_wane_adults] = waning2(ve,t,bdate,num_risk,num_ens,num_cat,vac,pop0);
% prot(:,t) = p1(:,1,1);
% end
% figure(2)
% set(gcf, 'Units', 'Normalized', 'OuterPosition', [0 0 1 1]);
% for c=1:num_cat
% subplot(6,2,c)
% hold on
% box on
% ax = gca;
% ax.LineWidth = 2;
%   plot(date1,prot(c,:),'LineWidth',3,'color', col3); % plot mean fit from sum of unobservered updates
%     title(xtitle(c));
%     set(gca,'fontsize',20);
% end
% lgd=legend({'Protection against susceptibility'},'Location','bestoutside');
% set(lgd,...
%     'Position',[0.011760328247092 0.863106683461427 0.215624994365499 0.134475593254945],'FontSize',12);
% hold off