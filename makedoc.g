#
# This file is a script which compiles the package manual.
#
if fail = LoadPackage("AutoDoc", "2018.02.14") then
    Error("AutoDoc version 2018.02.14 or newer is required.");
fi;

AutoDoc(rec(
    scaffold := rec(
        TitlePage := false,
        includes := [ "chapters.xml" ],
        bib := "InduceReduce",
        entities := rec(
            Irr := "<Alt Only=\"Text\">Irr</Alt><Alt Not=\"Text\">{\\textrm{Irr}}</Alt>",
            Ind := "<Alt Only=\"Text\">Ind</Alt><Alt Not=\"Text\">{\\textrm{Ind}}</Alt>",
        ),
    ),
    #extract_examples := true,
));
