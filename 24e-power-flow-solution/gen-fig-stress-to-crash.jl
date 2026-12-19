using DelimitedFiles, PyPlot

data28 = readdlm("data/case28_stress_to_crash.csv",',')
data64 = readdlm("data/n64_stress_to_crash.csv",',')

cmap = get_cmap("viridis")
styles = [("--","C0"), ("-","C0"),("--","C1"),("-","C1"),(":","black")]

figure(figsize=(10,6))

x1 = data28[2:end,1]
x2 = data64[2:end,1]

for i in 1:5
	subplot(2,2,1)
	PyPlot.semilogy(x1, Float64.(data28[2:end,1+i]), styles[i][1], color=styles[i][2], lw=2, label="i = $i")
	subplot(2,2,2)
	PyPlot.semilogy(x1, Float64.(data28[2:end,6+i]), styles[i][1], color=styles[i][2], lw=2, label="i = $i")

	subplot(2,2,3)
	PyPlot.semilogy(x2, Float64.(data64[2:end,1+i]), styles[i][1], color=styles[i][2], lw=2, label="i = $i")
	subplot(2,2,4)
	PyPlot.semilogy(x2, Float64.(data64[2:end,6+i]), styles[i][1], color=styles[i][2], lw=2, label="i = $i")
end

subplot(2,2,1)
axis([minimum(x1), maximum(x1), 1e-4, 1])
#axis([0, 1, 1e-4, 1])
xlabel("γ/γ*")
ylabel("p mean inaccuracy")
subplot(2,2,2)
axis([minimum(x1), maximum(x1), 1e-4, 1])
xlabel("γ/γ*")
ylabel("q mean inaccuracy")
subplot(2,2,3)
axis([minimum(x2), maximum(x2), 1e-4, 1])
xlabel("γ/γ*")
ylabel("p mean inaccuracy")
subplot(2,2,4)
axis([minimum(x2), maximum(x2), 1e-4, 1])
xlabel("γ/γ*")
ylabel("q mean inaccuracy")

PyPlot.tight_layout()



