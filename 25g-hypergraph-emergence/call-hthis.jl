using DelimitedFiles

function call_hthis(X::Matrix{Float64}, dX::Matrix{Float64}, λ::Float64, k_screen::Float64=5., keep::Union{Int64,Nothing}=nothing, center::Int64=1)
	writedlm("./X-temp.csv", X, ',')
	writedlm("./dX-temp.csv", dX, ',')
	writedlm("./lambda-temp.csv", λ, ',')
	writedlm("./k_screen-temp.csv", k_screen, ',')

	run(`python3 run-hthis.py`)


	raw = read("ainf2-temp.csv", String)
	Ainf2 = isempty(strip(raw)) ? zeros(0,0) : readdlm("ainf2-temp.csv",',')
	#Ainf2 = readdlm("ainf2-temp.csv",',')
	raw = read("ainf3-temp.csv", String)
	Ainf3 = isempty(strip(raw)) ? zeros(0,0) : readdlm("ainf3-temp.csv",',')
	#Ainf3 = readdlm("ainf3-temp.csv",',')

	rm("X-temp.csv")
	rm("dX-temp.csv")
	rm("lambda-temp.csv")
	rm("k_screen-temp.csv")
	rm("ainf2-temp.csv")
	rm("ainf3-temp.csv")
	
	return Ainf2, Ainf3
end




