nv = [6 8 10]; %number of polynomials to use in the tensor product
tols = zeros(numel(nv),1);

exp_const=(2*log(2)+3*log(5))/(log(2)+log(5)); %constant used to get tolerance of 5*10^(nv(k)-2)

for k=1:length(nv)
    tols(k)=10^(-(nv(k)-exp_const));
end

max_dim = 50;
start = 5; %first dimension to pose Poisson's equation


dims = start:max_dim;
nd = numel(dims);
nt = numel(nv);

Time   = zeros(nt, nd);
Err    = zeros(nt, nd);
TTrank = zeros(nt, nd);

ttrankexact=false; %whether we solve Poisson's equation with a solution which is separable or not.


poisson_TT_decomp(5, nv(1), tols(1), ttrankexact);
%Remove initial spike in time computation

for k = 1:nt
    for i = 1:nd
        fprintf("tol = %.0e, d = %d, nv=%i: \n", tols(k), dims(i),nv(k));
        %rng(0);
        [Time(k,i),  Err(k,i),TTrank(k,i)]=poisson_TT_decomp(dims(i), nv(k), tols(k), ttrankexact);
    end
end

save("Time,Err,TTrank", "Time","Err","Time")

labels = compose("nv = %i, tol=%.0e", nv(:), tols(:));

figure
subplot(1,3,1); plot(dims, Time);       xlabel("dimension"); title("Time");    legend(labels)
subplot(1,3,2); semilogy(dims, Err);    xlabel("dimension"); title("Error");   legend(labels)
subplot(1,3,3); plot(dims, TTrank);     xlabel("dimension"); title("TT rank"); legend(labels)

if ttrankexact
    str = sprintf("Convergence vs dim exact TT rank, max_dim=%i, tol according nv, max_nv=%i.pdf", max_dim, max(nv) );
else
    str = sprintf("Convergence vs dim not exact TT rank, max_dim=%i, tol according nv, max_nv=%i.pdf", max_dim, max(nv) );
end
exportgraphics(gcf, str, ContentType="vector")