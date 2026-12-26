function plot_diagnostics(out)
% Panel 1 replays saved inputs. Panel 2 uses fresh MATLAB Gaussian draws.
d=readtable(fullfile(out,'pilot_ratios.csv')); c=readtable(fullfile(out,'replay.csv'));
m=readtable(fullfile(out,'moments.csv'));
fig=figure('Visible','off','Color','w','Position',[30 30 1000 380]);
subplot(1,2,1); hold on
for i=1:2
    y=zeros(height(c),3);
    for j=1:height(c)
        ix=d.t==c.t(j); z=d.RF(ix); if i==1, z=d.point(ix); end
        z=sort(z); y(j,:)=[z(ceil(.05*numel(z))) median(z) z(ceil(.95*numel(z)))];
    end
    errorbar((1:height(c))'+(2*i-3)*.10,y(:,2),y(:,2)-y(:,1),y(:,3)-y(:,2),'o','LineStyle','none');
end
plot(1:height(c),c.cstar,'d','MarkerSize',7); xlim([.5 height(c)+.5]);
xticks(1:height(c));xticklabels(string(c.t)); xlabel('Selected columns');ylabel('Factor');
legend('Pointwise','Frobenius','Restricted'); title('sgN amplification');grid on
subplot(1,2,2); hold on
for t=[8 9 10 16]
    x=sort(m.ssgN2(m.t==t)); y=(numel(x):-1:1)'/numel(x);
    stairs(x,y,'LineWidth',1.5,'DisplayName',sprintf('t = %d',t));
end
set(gca,'XScale','log','YScale','log'); grid on; legend('show');
xlabel('Squared Frobenius error');ylabel('Empirical upper tail');title('ssgN on the identity');
print(fig,fullfile(out,'diagnostics.png'),'-dpng','-r180');close(fig)
end
