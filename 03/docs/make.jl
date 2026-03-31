using Definiteness
using Documenter

DocMeta.setdocmeta!(Definiteness, :DocTestSetup, :(using Definiteness); recursive=true)

makedocs(;
    modules=[Definiteness],
    authors="Marek Sobotka <sobotma8@fit.cvut.cz> and contributors",
    repo="https://gitlab.fit.cvut.cz/BI-JUL/B251/sobotma8/blob/{commit}{path}#{line}",
    sitename="Definiteness.jl",
    format=Documenter.HTML(;
        prettyurls=get(ENV, "CI", "false") == "true",
        canonical="https://bi-jul.pages.fit/Definiteness.jl",
        assets=String[],
    ),
    pages=[
        "Home" => "index.md",
    ],
    warnonly = true
)
