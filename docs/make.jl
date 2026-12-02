using Documenter, VVUQ

# one page per workflow, taken from the README of its folder
workflows = String[]
mkpath(joinpath(@__DIR__, "src", "workflows"))
for name in sort(readdir(joinpath(@__DIR__, "..", "workflows")))
    readme = joinpath(@__DIR__, "..", "workflows", name, "README.md")
    isfile(readme) || continue
    cp(readme, joinpath(@__DIR__, "src", "workflows", "$name.md"); force=true)
    push!(workflows, "workflows/$name.md")
end
cp(joinpath(@__DIR__, "..", "provenance", "README.md"), joinpath(@__DIR__, "src", "provenance.md"); force=true)

makedocs(;
    modules=[VVUQ],
    format=Documenter.HTML(),
    sitename="VVUQ",
    checkdocs=:none,
    pages=["index.md", "Workflows" => workflows, "Adding a workflow" => "adding.md", "Provenance" => "provenance.md", "API Reference" => "api.md"],
    warnonly=true
)

# The stable documentation (https://projecttorreypines.github.io/VVUQ.jl/stable) is built from the latest tagged
# release, the development documentation (.../dev) from the latest commit on `devbranch`.
deploydocs(;
    repo="github.com/ProjectTorreyPines/VVUQ.jl.git",
    target="build",
    branch="gh-pages",
    devbranch="master",
    versions=["stable" => "v^", "v#.#"]
)
