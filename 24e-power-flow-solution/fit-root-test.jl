using PyPlot, LinearAlgebra, DelimitedFiles

function fit_root_test(y::Vector{Float64}, k0::Int64=50, verb::Bool=false)
	k0 = 50
	T = length(y)
	ks = k0:T
	
	t = length(ks)
	A = sum(log.(ks)./ks)
	B = sum(1 ./ks)
	D = sum(y[ks])
	E = sum((log.(ks)./ks).^2)
	F = sum(log.(ks)./(ks.^2))
	G = sum(y[ks].*log.(ks)./ks)
	H = sum(1 ./(ks.^2))
	I = sum(y[ks]./ks)
	
	abc = inv([t A B;A E F;B F H])*[D,G,I]
	a = abc[1]
	b = abc[2]
	c = abc[3]
	
	r = 1/a
	α = b*r + 1
	
	if verb
		@info "r = $r, α = $α"
	end

	return r, α, a, b, c
end

Y = readdlm("data/h_inf_root_tests.csv",',')
#Y = readdlm("data/h_root_tests.csv",',')

i = rand(1:1000)

y = Float64.(Y[2:end,i])
k0 = 50
T = length(y)
ks = k0:T

r,α,a,b,c = fit_root_test(y,k0,true)

figure(1,(6,3))

PyPlot.plot(1:T,y)
PyPlot.plot(ks,a .+ b*log.(ks)./ks .+ c./ks,"--",lw=2)
PyPlot.plot([1,T],[1/r,1/r],"--k")
title("Run $i: r = $(round(r,digits=2)), α = $(round(α,digits=2))")
xlabel("i")
ylabel("||h_i||^{1/i}")

tight_layout()

################

rs = Float64[]
αs = Float64[]

for i in 1:1000
	y = Float64.(Y[2:end,i])
	r,α,a,b,c = fit_root_test(y)

	push!(rs,r)
	push!(αs,α)
end

figure(2,(3.5,3))
PyPlot.hist(rs,30)
title("Histogram 1000")
xlabel("r")
ylabel("occurences")
tight_layout()

figure(3,(3.5,3))
PyPlot.hist(αs,30)
xlabel("α")
ylabel("occurences")
tight_layout()

###########
Z = readdlm("data/canon_h_inf_root_tests.csv",',')

rc = Float64[]
αc = Float64[]
for i in 1:50
	z = Float64.(Z[2:end,i])
	r,α,a,b,c = fit_root_test(z)

	push!(rc,r)
	push!(αc,α)
end

xmin = minimum([rs;rc])
xmax = maximum([rs;rc])
dx = xmax-xmin

figure(4,(3.5,5))
subplot2grid((5,1),(0,0),rowspan=3)
PyPlot.hist(rs,30)
gca().set_xlim(xmin-.02*dx,xmax+.02*dx)
ylabel("occurences")
subplot2grid((5,1),(3,0))
PyPlot.boxplot(rs,vert=false)
gca().set_xlim(xmin-.02*dx,xmax+.02*dx)
yticks([1,],["random",],rotation=90)
subplot2grid((5,1),(4,0))
PyPlot.boxplot(rc,vert=false)
gca().set_xlim(xmin-.02*dx,xmax+.02*dx)
xlabel("r")
yticks([1,],["canonical",],rotation=90)
tight_layout()



