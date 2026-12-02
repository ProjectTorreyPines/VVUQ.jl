using Documenter, VVUQ

makedocs(;
    modules=[VVUQ],
    format=Documenter.HTML(),
    sitename="VVUQ",
    checkdocs=:none,
    pages=["index.md", "Workflow" => "workflow.md", "Slice lists" => "lists.md", "API Reference" => "api.md"],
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
