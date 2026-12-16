## Draw vignettes/class-diagram.png, the simplified UML class diagram of
## MiRNANameConverter shown in the vignette. Run from the package root after
## adding or removing an exported method:
##   Rscript data-raw/class-diagram.R

slots = c(".currentVersion : numeric", ".dbconn : RSQLite::SQLiteConnection",
          ".nOrganisms : integer", ".nTotalEntries : integer",
          ".validVersions : numeric vector",
          ".validOrganisms : character vector");
methods = c("annotateMiRNAs()", "assessVersion()", "checkMiRNAName()",
            "currentVersion()", "getExternalLinks()", "getMatures()",
            "getMirnasForMirbaseVersion()", "getPrecursors()",
            "MiRNANameConverter()", "nOrganisms()", "nTotalEntries()",
            "saveResults()", "show()", "translateMiRNAName()",
            "validOrganisms()", "validVersions()");

lineH = 29;                       # pixels per text line
titleH = 70;
w = 380;
h = titleH + (length(slots) + length(methods)) * lineH + 2 * 16;
png(file.path("vignettes", "class-diagram.png"), width = w, height = h,
    res = 96);
par(mar = c(0, 0, 0, 0), family = "sans");
plot.new();
plot.window(xlim = c(0, w), ylim = c(h, 0), xaxs = "i", yaxs = "i");
y1 = titleH;
y2 = y1 + length(slots) * lineH + 16;
rect(2, 2, w - 2, h - 2, lwd = 2);
segments(2, c(y1, y2), w - 2, c(y1, y2), lwd = 2);
text(w / 2, titleH / 2, "MiRNANameConverter", font = 2, cex = 1.35);
text(14, y1 + 8 + (seq_along(slots) - 0.5) * lineH, paste("-", slots),
     adj = c(0, 0.5), cex = 1);
text(14, y2 + 8 + (seq_along(methods) - 0.5) * lineH, paste("+", methods),
     adj = c(0, 0.5), cex = 1);
invisible(dev.off());
