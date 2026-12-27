library(shiny)
library(ape)
library(SYNNER)
#setwd("~/Documents/programs/R/SYNNER_R1/NEW/inst/shiny")
#runApp("~/Documents/programs/R/SYNNER_R1/NEW/inst/shiny/app.R")

# R working directory at launch. shiny::runApp() changes the working directory to the app
# folder, so run_shiny() captures getwd() first and passes it on with
# shinyOptions(initial_wd = getwd()). Every working-directory box starts there and every
# "Use R Working Directory" button returns to it.
initial_wd <- getShinyOption("initial_wd", default = getOption("SYNNER.initial_wd", default = getwd()))

# The working directory is chosen only on Step 1; every later step reads it from there.
working_dir_all <- function(input) {
  d <- input$working_dir_step1
  if (is.null(d) || length(d) != 1 || is.na(d) || !nzchar(trimws(d))) initial_wd else d
}

# The R session may still hold an older SYNNER in memory after an update: this screen would then call
# old functions (e.g. "Unknown taxon: 234567" when typing on several cells). Stop with a clear message.
if (utils::compareVersion(as.character(getNamespaceVersion("SYNNER")), "1.0.9") < 0)
  stop("An older SYNNER (", getNamespaceVersion("SYNNER"), ") is still loaded in this R session. ",
       "Restart R (RStudio: Session > Restart R), then run library(SYNNER) and run_shiny() again.",
       call. = FALSE)

# Matrix and tree chosen in Step 1: the uploaded files, or the packaged test data (inst/extdata).
# Used by Step 1 and by the "Step 2: Matrix & Trace" tab, so both always look at the same files.
# Each returns NULL (nothing chosen yet) or a list with $datapath and $name.
pick_matrix <- function(input) {
  if (isTRUE(input$use_test_data) && !is.null(input$test_set)) {
    f <- test_files(input$test_set)$matrix
    list(datapath = system.file("extdata", f, package = "SYNNER"), name = f)
  }
  else input$matrix_file
}
pick_tree <- function(input) {
  if (isTRUE(input$use_test_data) && !is.null(input$test_set)) {
    f <- test_files(input$test_set)$tree
    list(datapath = system.file("extdata", f, package = "SYNNER"), name = f)
  }
  else input$tree_file
}

# Packaged test data in inst/extdata: "Test data 1" = test_matrix.phy + test_tree.tre,
# "Test data 2" = test2_matrix.phy + test2_tree.tre (same formats). Only complete sets are offered.
test_files <- function(set) {
  pre <- if (as.character(set) == "1") "test" else paste0("test", set)
  list(matrix = paste0(pre, "_matrix.phy"), tree = paste0(pre, "_tree.tre"))
}
test_choices <- function() {
  ok <- Filter(function(k) {
    f <- test_files(k)
    all(nzchar(c(system.file("extdata", f$matrix, package = "SYNNER"),
                 system.file("extdata", f$tree, package = "SYNNER"))))
  }, 1:2)
  setNames(as.character(ok), paste("Test data", ok))
}

# ============ UI MODULES ============

# UI for Step 1
ui_step1 <- function() {
  fluidRow(
    column(4,
           wellPanel(
             h4("Optimization Method"),
             radioButtons("opt_method", NULL,
                          c("Native MP (R, no TNT needed)" = "native",
                            "TNT" = "tnt"), selected = "native"),
             helpText("Native MP: Steps 3-5 are not needed (use Step 2, Matrix & Trace, and Step 6, Plot Tree). TNT: all steps."),
             hr(),
             h4("Input Files"),
             fileInput("matrix_file", "Matrix File", accept = c(".phy", ".tnt")),
             radioButtons("format", "Matrix Format:", c("Phylip" = "phylip", "TNT" = "tnt")),
             fileInput("tree_file", "Tree File", accept = c(".tre", ".nwk", ".tnt")),
             radioButtons("tree_format", "Tree Format:", 
                          c("Newick" = "newick", "TNT" = "tnt"),
                          selected = "newick"),
             checkboxInput("use_test_data", "Use packaged test data instead of uploaded files", FALSE),
             conditionalPanel("input.use_test_data",
               selectInput("test_set", "Test data", test_choices())),
             hr(),
             h4("Outgroup"),
             selectizeInput("outgroup", "Outgroup taxa (optional):", choices = NULL, multiple = TRUE,
                            options = list(placeholder = "Tree as given (no re-rooting)")),
             helpText("Roots the tree on the selected taxa. Native: one or several taxa (must form a clade). ",
                      "TNT: only the first selected taxon is used; the tree is re-rooted on it and it is written ",
                      "first in the matrix (TNT's outgroup)."),
             hr(),
             h5("Working Directory"),
             textInput("working_dir_step1", "Working Directory:", 
                       value = initial_wd),
             helpText("Directory where files will be saved"),
             actionButton("use_current_dir_step1", "Use R Working Directory", style = "width:100%"),
             br(), br(),
             actionButton("use_temp_dir_step1", "Use Temp Directory", style = "width:100%"),
             hr(),
             conditionalPanel("input.opt_method == 'tnt'",
               textInput("output_matrix_name", "Matrix Output:", "matrix.tnt"),
               textInput("output_tree_name", "Tree Output:", "tree.tnt"),
               hr(),
               actionButton("create_files", "Create TNT Files", class = "btn-primary", style = "width:100%")),
             conditionalPanel("input.opt_method != 'tnt'",
               hr(),
               selectInput("native_ambig", "Select native parsimony algorithm",
                           c("TNT-like (unambiguous only)" = "none",
                             "ACCTRAN (changes toward the root)" = "acctran",
                             "DELTRAN (changes toward the tips)" = "deltran")),
               radioButtons("native_base", "Character numbering",
                            c("TNT style (starts at 0)" = "0", "Starts at 1" = "1")),
               actionButton("run_native_btn", "Run Native Optimization",
                            class = "btn-info", style = "width:100%")),
           )
    ),
    column(8,
           verbatimTextOutput("status_step1"),
           hr(),
           verbatimTextOutput("file_info")
    )
  )
}


# UI for Step 3 - Script
ui_step2 <- function() {
  fluidRow(
    column(4,
           wellPanel(
             h4("Script Settings"),
             textInput("script_filename", "Script Name:", "SYNNER.tnt"),
             textInput("custom_matrix_name", "Matrix in script:", "matrix.tnt"),
             textInput("custom_tree_name", "Tree in script:", "tree.tnt"),
             hr(),
             actionButton("generate_script", "Generate Script", class = "btn-primary", style = "width:100%"),
             br(), br(),
             downloadButton("download_script", "Download Script", style = "width:100%")
           )
    ),
    column(8,
           verbatimTextOutput("status_step2"),
           hr(),
           h4("Script Preview"),
           verbatimTextOutput("script_preview")
    )
  )
}

# UI for Step 4 - Run TNT
ui_step3 <- function() {
  fluidRow(
    column(4,
           wellPanel(
             h4("TNT Configuration"),
             textInput("tnt_path", "TNT Executable Path:", 
                       value = "",
                       placeholder = "e.g., /home/user/TNT/tnt or C:/TNT/tnt.exe"),
             helpText("Enter the full path to your TNT executable file"),
             hr(),
             textInput("run_script_name", "Script to Run:", "SYNNER.tnt"),
             actionButton("run_tnt_btn", "Run TNT", 
                          class = "btn-success", style = "width:100%"),
             br(), br(),
             actionButton("clear_output", "Clear Output", 
                          class = "btn-secondary", style = "width:100%")
           )
    ),
    column(8,
           h4("TNT Execution Status"),
           verbatimTextOutput("tnt_status"),
           hr(),
           h4("Output Log"),
           verbatimTextOutput("tnt_output"),
           hr(),
           conditionalPanel(
             condition = "output.tnt_complete",
             downloadButton("download_log", "Download Log File"),
             downloadButton("download_results", "Download Results")
           )
    )
  )
}


# UI for Step 5 - Parse Synapomorphies
ui_step4 <- function() {
  fluidRow(
    column(4,
           wellPanel(
             h4("Parse Synapomorphies"),
             textInput("log_file_name", "Log File Name:", "SYNNER-LOG.txt"),
             actionButton("parse_synapo", "Parse Synapomorphies", 
                          class = "btn-primary", style = "width:100%"),
             br(), br(),
             downloadButton("download_synapo_csv", "Download as CSV", style = "width:100%"),
             br(), br(),
             downloadButton("download_synapo_tsv", "Download as TSV", style = "width:100%"),
             hr(),
             # MERGED TREE PROCESSING SECTION
             h4("Tree Processing"),
             h5("Input Files"),
             textInput("nexus_file_name", "Nexus File:", "OUTPUT.nex"),
             textInput("ml_tree_file", "ML Tree File (optional):", "tree.tre"),
             h5("Output Files"),
             textInput("output_tree_name_step4", "Cleaned Tree Output:", "OUTPUT_mod.tre"),
             textInput("final_tree_output", "Final Tree Output:", "OUTPUT_TREE.tre"),
             textInput("final_ml_tree_output", "ML Tree with Labels:", "tree_with_labels.tre"),
             checkboxInput("include_tip_vals", "Include Tip Values", value = FALSE),
             actionButton("tree_processing", "Tree Processing", 
                          class = "btn-info", style = "width:100%"),
             br(), br(),
             downloadButton("download_cleaned_tree", "Download Cleaned Tree", style = "width:100%"),
             br(), br(),
             downloadButton("download_processed_tree", "Download Processed Tree", style = "width:100%"),
             br(), br(),
             downloadButton("download_ml_tree", "Download ML Tree with Labels", style = "width:100%"),
             hr(),
             h4("Tree Preview"),
             actionButton("preview_tree", "Preview Tree with Labels", 
                          class = "btn-info", style = "width:100%")
           )
    ),
    column(8,
           h4("Parsing Status"),
           verbatimTextOutput("status_step4"),
           hr(),
           h4("Synapomorphy Summary"),
           verbatimTextOutput("synapo_summary"),
           hr(),
           h4("Data Preview (first 50 rows)"),
           tableOutput("synapo_table"),
           hr(),
           h4("Tree Preview"),
           plotOutput("tree_preview", height = "600px")
    )
  )
}

####
# UI for Step 6 - Plot Tree
ui_step5 <- function() {
  fluidRow(
    column(4,
           wellPanel(
             h4("Plot Tree with Synapomorphies"),
             textInput("plot_tree_file", "Tree File:", "OUTPUT_TREE.tre"),
             textInput("plot_synapo_file", "Synapomorphies File:", "synapomorphies.csv"),
             h5("Plot Settings"),
             textInput("plot_title", "Plot Title:", value = "Phylogenetic Tree with Character State Changes"),
             helpText("Type any title; leave empty for no title. The preview updates as you type."),
             numericInput("branch_scaling", "Branch Scaling Factor:", 0.45, min = 0, max = 1, step = 0.05),
             numericInput("plot_width", "Plot Width (inches):", 20, min = 5, max = 30),
             numericInput("plot_height", "Plot Height (inches):", 15, min = 5, max = 30),
             numericInput("circle_size", "Circle Size Factor:", 0.010, min = 0.005, max = 0.03, step = 0.001),
             numericInput("label_offset", "Label Offset:", 1.2, min = 0.5, max = 3, step = 0.1),
             numericInput("circle_text_size", "Circle Text Size:", 1.5, min = 0.5, max = 2, step = 0.1),
             numericInput("label_text_size", "Label Text Size:", 1.5, min = 0.5, max = 2, step = 0.1),
             numericInput("tip_label_size", "Tip Label Size:", 1.5, min = 0.5, max = 3, step = 0.1),
             checkboxInput("ladderize_tree", "Ladderize Tree", value = TRUE),
             textInput("extract_node", "Extract Node (optional):", value = ""),
             helpText("Enter node label, 'Node N' format, or node number to extract a specific clade"),
             checkboxInput("show_legend", "Show Legend", value = FALSE),
             checkboxInput("show_node_labels", "Show Node Labels", value = FALSE),
             conditionalPanel("input.show_node_labels",
               numericInput("node_label_size", "Node Label Size:", 1.0, min = 0.3, max = 3, step = 0.1)),
             hr(),
             textInput("pdf_output_name", "PDF Output (optional):", "phylogeny_plot.pdf"),
             textInput("csv_output_name", "Character Types CSV:", "character_types.csv"),
             hr(),
             actionButton("generate_plot", "Generate Plot", 
                          class = "btn-success", style = "width:100%"),
             br(), br(),
             downloadButton("download_plot_pdf", "Download PDF", style = "width:100%"),
             br(), br(),
             downloadButton("download_char_csv", "Download Character Types CSV", style = "width:100%")
           )
    ),
    column(8,
           h4("Plotting Status"),
           verbatimTextOutput("status_step5"),
           hr(),
           h4("Plot Preview"),
           plotOutput("tree_plot", height = "600px")
    )
  )
}



ui_step7 <- function() {
  fluidRow(
    column(6, offset = 3,
           wellPanel(
             h4("Start Over"),
             p("Clears everything this session holds (uploaded files, results of every step, plots, ",
               "messages and all settings) and returns to Step 1, as if you had just opened the app. ",
               "Use it before a new analysis so nothing from the previous one carries over."),
             checkboxInput("reset_delete_files",
                           "Also delete the files this session wrote to the working directory", value = FALSE),
             helpText("Optional. Only files the app wrote in this session are deleted (you see the list ",
                      "and confirm first); your original matrix and tree are never touched. ",
                      "Leave unticked to keep every file."),
             actionButton("start_over_btn", "Start Over", icon = icon("rotate-right"),
                          class = "btn-danger", style = "width:100%")
           )
    )
  )
}

# JavaScript of the matrix window. A click selects the character (matrix_char_click). In Edit mode
# (wrapper has class "editable") cells are selected like in a spreadsheet (click, drag, Shift, Ctrl/Cmd;
# dragging over taxon names picks those taxa in the highlighted characters). Typing a state sends all the
# selected cells at once (matrix_cells_set). Use only single quotes inside this string.
matrix_js <- "
window.synnerCells = new Set();          // selected cells, as 'row:character'
window.synnerAnchor = null;
window.synnerDrag = null;
window.synnerKeep = false;              // keep the selection across the redraw after a typed edit
function synnerBox() { var b = document.querySelector('.synner-mx'); return b && b.classList.contains('editable') ? b : null; }
function synnerKey(td) { return td.parentNode.getAttribute('data-t') + ':' + td.getAttribute('data-c'); }
function synnerPaint() {
  var b = synnerBox();
  document.querySelectorAll('.synner-mx td').forEach(function(td) {
    td.classList.toggle('pick', !!b && window.synnerCells.has(synnerKey(td))); });
  var info = document.getElementById('synner-cellinfo'), n = window.synnerCells.size;
  if (info) info.textContent = b && n ? n + (n === 1 ? ' cell' : ' cells') +
    ' selected: type 0-9, ? or - to set; Enter or [ for a polymorphism; Esc to clear.' : '';
}
function synnerClear() { window.synnerCells.clear(); window.synnerAnchor = null; synnerPaint(); }
// rectangle between two cells; dragging over taxon names uses the highlighted character columns
function synnerRect(from, to) {
  var b = synnerBox(); if (!b) return [];
  var t1 = Math.min(from.t, to.t), t2 = Math.max(from.t, to.t), cols;
  if (from.c === null) {
    var h = document.getElementById('synner-cols');
    cols = h ? h.getAttribute('data-cols').split(',') : [];
  } else {
    cols = [];
    var c2 = to.c === null ? from.c : to.c;
    for (var c = Math.min(from.c, c2); c <= Math.max(from.c, c2); c++) cols.push(String(c));
  }
  var out = [];
  for (var t = t1; t <= t2; t++) cols.forEach(function(c) {
    if (b.querySelector('tr[data-t=' + CSS.escape(String(t)) + '] td[data-c=' + CSS.escape(c) + ']')) out.push(t + ':' + c); });
  return out;
}
function synnerAt(el) {
  var cell = el && el.closest ? el.closest('.synner-mx tbody td, .synner-mx tbody th.tx') : null;
  if (!cell) return null;
  return {t: parseInt(cell.parentNode.getAttribute('data-t')),
          c: cell.tagName === 'TD' ? parseInt(cell.getAttribute('data-c')) : null, el: cell};
}
function synnerExtend(to) {
  var d = window.synnerDrag;
  window.synnerCells = new Set(d.base);
  synnerRect(d.from, to).forEach(function(k) { if (d.remove) window.synnerCells.delete(k); else window.synnerCells.add(k); });
  synnerPaint();
}
function synnerSend(value) {
  var b = synnerBox(); if (!b || !window.synnerCells.size) return;
  var t = [], c = [];
  window.synnerCells.forEach(function(k) { var p = k.split(':'); t.push(parseInt(p[0])); c.push(parseInt(p[1])); });
  window.synnerScroll = [b.scrollLeft, b.scrollTop]; window.synnerKeep = true;
  setTimeout(function() { window.synnerScroll = null; }, 4000);
  Shiny.setInputValue('matrix_cells_set', {t: t, c: c, v: value, r: Math.random()}, {priority: 'event'});
}
// text box for values longer than one key, such as [01]
function synnerType(td, start) {
  if (!td || td.querySelector('input')) return;
  var old = td.textContent, done = false, inp = document.createElement('input');
  inp.type = 'text'; inp.value = start; inp.className = 'synner-cell-input'; inp.maxLength = 14;
  inp.setAttribute('autocomplete', 'off'); inp.setAttribute('spellcheck', 'false');
  td.textContent = ''; td.appendChild(inp); inp.focus();
  function finish(commit) {
    if (done) return; done = true;
    var v = inp.value.trim();
    td.textContent = old;
    if (commit && v) synnerSend(v);
  }
  inp.addEventListener('keydown', function(e) {
    e.stopPropagation();
    if (e.key === 'Enter') { e.preventDefault(); finish(true); }
    else if (e.key === 'Escape') { e.preventDefault(); finish(false); }
  });
  inp.addEventListener('blur', function() { finish(true); });
}
document.addEventListener('mousedown', function(ev) {
  if (ev.button !== 0 || ev.target.classList.contains('synner-cell-input')) return;
  var b = synnerBox();
  if (!b || !b.contains(ev.target)) { window.synnerKeep = false; synnerClear(); return; }
  var at = synnerAt(ev.target);
  if (!at) { if (ev.target.closest('thead th')) synnerClear(); return; }
  ev.preventDefault();
  if (document.activeElement) document.activeElement.blur();
  var add = ev.ctrlKey || ev.metaKey;
  var from = ev.shiftKey && window.synnerAnchor ? window.synnerAnchor : {t: at.t, c: at.c};
  var k = at.c === null ? null : at.t + ':' + at.c;
  window.synnerDrag = {from: from, base: add ? Array.from(window.synnerCells) : [],
                       remove: add && k !== null && window.synnerCells.has(k)};
  window.synnerAnchor = from;
  synnerExtend(at);
});
document.addEventListener('mouseover', function(ev) {
  if (!window.synnerDrag) return;
  var at = synnerAt(ev.target); if (at) synnerExtend(at);
});
document.addEventListener('mouseup', function() { window.synnerDrag = null; });
document.addEventListener('dblclick', function(ev) {
  var at = synnerBox() && synnerAt(ev.target);
  if (at && at.c !== null) synnerType(at.el, '');
});
document.addEventListener('keydown', function(e) {
  var b = synnerBox();
  if (!b || !b.offsetParent || !window.synnerCells.size || e.ctrlKey || e.metaKey) return;
  if (e.target.closest && e.target.closest('input, textarea, select, button, .modal')) return;
  if (e.key === 'Escape') { synnerClear(); return; }
  if (/^[0-9?-]$/.test(e.key)) { e.preventDefault(); synnerSend(e.key); }
  else if (e.key === 'Enter' || e.key === '[') {
    e.preventDefault();
    synnerType(b.querySelector('td.pick'), e.key === '[' ? '[' : '');
  }
});
window.synnerClick = function(ev) {
  var t = ev.target.closest('[data-c]'); if (!t || ev.target.classList.contains('synner-cell-input')) return;
  var c = parseInt(t.getAttribute('data-c'));
  var box = t.closest('.synner-mx');
  if (box && box.classList.contains('editable') && t.tagName === 'TH') {
    var multi = document.getElementById('edit_multi');
    var toggle = ev.ctrlKey || ev.metaKey || (multi && multi.checked);
    var range = ev.shiftKey;
    Shiny.setInputValue('matrix_char_select',
      {c: c, toggle: !!toggle, range: !!range, r: Math.random()}, {priority: 'event'});
    if (toggle || range) return;
  }
  Shiny.setInputValue('matrix_char_click', c, {priority: 'event'});
};
$(document).on('shiny:value', function(e) {
  if (e.name !== 'matrix_table') return;
  [0, 60, 200].forEach(function(ms) { setTimeout(function() {
    var s = window.synnerScroll, b = document.querySelector('.synner-mx');
    if (s && b) { b.scrollLeft = s[0]; b.scrollTop = s[1]; }
    if (window.synnerKeep) synnerPaint(); else synnerClear(); }, ms); });
});
"

# UI for "Step 2: Matrix & Trace": the phenotypic matrix and the optimization of
# one character at a time over the tree ("Trace Character History").
ui_trace <- function() {
  sc <- SYNNER::state_colors(as.character(0:9))
  tint <- grDevices::adjustcolor(sc, alpha.f = 0.38)
  css <- paste0(
    ".synner-mx{max-height:430px;overflow:auto;border:1px solid #aaa;background:#fff;margin-bottom:8px}",
    "table.synner-matrix{border-collapse:separate;border-spacing:0;font-size:15px;line-height:1.25}",
    ".synner-matrix th,.synner-matrix td{border-right:1px solid #c4c4c4;border-bottom:1px solid #c4c4c4;",
    "padding:3px 10px;text-align:center;min-width:36px}",
    ".synner-matrix thead th{position:sticky;top:0;z-index:3;background:#e4e4e4;font-weight:normal;cursor:pointer}",
    ".synner-matrix thead th:hover{background:#d3d3d3}",
    ".synner-matrix th.tx{position:sticky;left:0;z-index:2;background:#ececec;text-align:left;",
    "white-space:nowrap;font-weight:normal;cursor:default;font-size:15px}",
    ".synner-matrix th.tx .rn{display:inline-block;min-width:24px;margin-right:8px;color:#666;text-align:right}",
    ".synner-matrix th.corner{position:sticky;left:0;top:0;z-index:4;background:#e4e4e4;text-align:left;cursor:default;font-size:17px}",
    ".synner-matrix td{cursor:pointer}.synner-matrix td:hover{box-shadow:inset 0 0 0 1px #777}",
    ".synner-matrix td.q,.synner-matrix td.g{color:#8a8a8a}.synner-matrix td.p{font-size:12px;padding:3px 4px}",
    paste0(".synner-matrix.colored td.s", 0:9, "{background:", tint, "}", collapse = ""),
    ".synner-key{display:inline-block;width:11px;height:11px;border:1px solid #444;margin:0 3px -1px 10px}",
    ".synner-matrix td.e{outline:2px solid #2d7ff9;outline-offset:-2px}",
    ".synner-mx.editable td{cursor:cell}",
    ".synner-mx.editable th.tx{cursor:ns-resize}",
    ".synner-matrix.colored td.pick,.synner-matrix td.pick{background:#b3d4fc;outline:1px solid #1a5fc4;outline-offset:-1px}",
    ".synner-mx.editable td,.synner-mx.editable th{-webkit-user-select:none;user-select:none}",
    ".synner-cell-input{width:100%;min-width:2.4em;box-sizing:border-box;border:0;outline:2px solid #2d7ff9;",
    "outline-offset:-2px;text-align:center;font:inherit;padding:0;margin:0;background:#fff;color:#000}",
    ".synner-toggle{font-weight:600}")
  fluidRow(
    tags$head(tags$style(HTML(css)), tags$script(HTML(matrix_js))),
    column(3,
      wellPanel(
        h4("Edit matrix"),
        checkboxInput("edit_mode", "Edit mode", FALSE),
        textOutput("edit_status"),
        conditionalPanel("input.edit_mode",
          helpText("Click or drag over cells (or taxon names), then type a state: a digit 0-9, ? (missing) ",
                   "or - (inapplicable). It is applied to every selected cell. For a polymorphism such as [01], ",
                   "type [ or double-click, then press Enter. Edited cells are outlined in blue. ",
                   "Your files are never changed."),
          helpText(HTML("<b>Select several characters:</b> Ctrl-click (Cmd-click on Mac) adds or removes one, ",
                        "Shift-click selects a range. Click a column header without a key to start over.")),
          checkboxInput("edit_multi", "Select several by clicking column headers (no keys, for touch screens)", FALSE),
          div(style = "font-weight:600;margin-bottom:6px", textOutput("edit_selection")),
          actionButton("edit_clear_sel", "Clear selection", class = "btn-sm"),
          br(), br(),
          textInput("edit_bulk_state", "New state for the selected characters:", ""),
          selectizeInput("edit_bulk_taxa", "In these taxa (empty = all taxa):", choices = NULL, multiple = TRUE),
          actionButton("edit_bulk_apply", "Apply to selected", class = "btn-sm"),
          hr(),
          div(style = "display:flex;gap:6px;flex-wrap:wrap;margin-bottom:8px",
              actionButton("edit_add", "Add character after selected", icon = icon("plus"), class = "btn-sm"),
              actionButton("edit_remove", "Remove selected", icon = icon("minus"), class = "btn-sm")),
          textInput("edit_new_state", "State given to every taxon in a new character:", "?"),
          hr(),
          textInput("edit_char_name", "Name of the selected character:", ""),
          actionButton("edit_char_name_save", "Save character name", class = "btn-sm"),
          br(), br(),
          selectInput("edit_state_pick", "Name a state of the selected character:", as.character(0:9)),
          textInput("edit_state_name", "State name:", ""),
          actionButton("edit_state_name_save", "Save state name", class = "btn-sm"),
          hr(),
          div(style = "display:flex;gap:6px",
              actionButton("edit_undo", "Undo", icon = icon("rotate-left"), class = "btn-sm"),
              actionButton("edit_reset", "Reset all edits", class = "btn-sm")),
          hr(),
          fileInput("names_import", "Import matrix data (.csv from 'Export matrix data')",
                    accept = c(".csv", "text/csv"), buttonLabel = "Browse...", placeholder = "no file"),
          helpText("Replaces all character and state names with those in the file, to continue earlier work.")),
        hr(),
        downloadButton("matrix_phy", "Export matrix", style = "width:100%"),
        br(), br(),
        downloadButton("names_csv", "Export matrix data", style = "width:100%"),
        helpText("Export matrix: Phylip file. Export matrix data: .csv with the character and state names.")
      ),
      wellPanel(
        h4("Data"),
        uiOutput("trace_source"),
        radioButtons("trace_base", "Character numbering",
                     c("TNT style (starts at 0)" = "0", "R style (starts at 1)" = "1")),
        helpText("Follows the setting in Step 1 (Native) until you change it here."),
        hr(),
        h4("Trace character history"),
        div(style = "display:flex;gap:6px;align-items:flex-end",
            actionButton("trace_prev", HTML("&#9664;"), title = "Previous character", style = "margin-bottom:15px"),
            div(style = "flex:1", numericInput("trace_char", "Character:", value = 0, min = 0, step = 1, width = "100%")),
            actionButton("trace_next", HTML("&#9654;"), title = "Next character", style = "margin-bottom:15px")),
        helpText("Step through the characters with the arrows, type a number, or click a column of the matrix."),
        radioButtons("trace_mode", "Ancestral states",
                     c("All most-parsimonious states (ambiguous nodes as pies)" = "all",
                       "ACCTRAN (changes toward the root)" = "acctran",
                       "DELTRAN (changes toward the tips)" = "deltran")),
        checkboxInput("trace_branch_colors", "Colour branches by state", TRUE),
        checkboxInput("trace_show_changes", "Mark changes on branches", TRUE),
        checkboxInput("trace_tip_states", "Show tip states", FALSE),
        checkboxInput("trace_node_ids", "Show node numbers (Node k)", FALSE),
        checkboxInput("trace_ladderize", "Ladderize tree", TRUE),
        numericInput("trace_label_size", "Tip label size:", 1, min = 0.3, max = 3, step = 0.1),
        numericInput("trace_node_size", "Circle size:", 1, min = 0.3, max = 3, step = 0.1),
        hr(),
        h4("PDF export size"),
        checkboxInput("trace_pdf_custom", "Set PDF width and height", FALSE),
        conditionalPanel("input.trace_pdf_custom",
          numericInput("trace_pdf_width", "PDF width (inches):", 11, min = 3, max = 50, step = 0.5),
          numericInput("trace_pdf_height", "PDF height (inches):", 8, min = 3, max = 50, step = 0.5)),
        helpText("Unchecked: the size is chosen automatically from the number of taxa. ",
                 "Applies to both PDF downloads below."),
        downloadButton("trace_pdf", "PDF: this character", style = "width:100%"),
        br(), br(),
        downloadButton("trace_pdf_all", "PDF: all characters (one page each)", style = "width:100%")
      )
    ),
    column(9,
      div(style = "margin-bottom:10px",
          actionButton("toggle_matrix", "Hide phenotypic matrix", icon = icon("eye-slash"),
                       class = "btn-default synner-toggle"),
          span(style = "color:#777;margin-left:10px", "show or hide the character matrix")),
      conditionalPanel("input.toggle_matrix % 2 == 0",
        wellPanel(
          h4("Phenotypic matrix"),
          textOutput("matrix_range"),
          div(style = "display:flex;gap:8px;align-items:center;flex-wrap:wrap;margin:6px 0 8px",
              actionButton("matrix_prev", HTML("&laquo; previous block"), class = "btn-sm"),
              actionButton("matrix_next", HTML("next block &raquo;"), class = "btn-sm"),
              div(style = "width:150px;margin-bottom:-12px",
                  selectInput("matrix_block", NULL, c("25 characters" = 25, "50 characters" = 50,
                                                      "100 characters" = 100, "200 characters" = 200), selected = 50)),
              checkboxInput("matrix_color", "Colour cells by state", TRUE)),
          uiOutput("matrix_sel_style"),
          uiOutput("matrix_table"),
          div(id = "synner-cellinfo", style = "color:#1a5fc4;font-weight:600"),
          helpText(HTML("<b>[01]</b> polymorphism &nbsp; <b>?</b> missing &nbsp; <b>-</b> inapplicable. ",
                        "Click a column header or a cell to trace that character below."))
        )
      ),
      wellPanel(
        verbatimTextOutput("trace_info"),
        plotOutput("trace_plot", height = "auto"),
        hr(),
        uiOutput("trace_changes_title"),
        tableOutput("trace_changes")
      )
    )
  )
}


# ============ MAIN UI ============

ui <- navbarPage(
  "SYNNER Pipeline", id = "nav",
  tabPanel("Step 1: Files", icon = icon("file"), ui_step1()),
  tabPanel("Step 2: Matrix & Trace", icon = icon("sitemap"), ui_trace()),
  tabPanel("Step 3: Script", icon = icon("code"), ui_step2()),
  tabPanel("Step 4: Run TNT", icon = icon("play"), ui_step3()),
  tabPanel("Step 5: Parse Results", icon = icon("table"), ui_step4()),
  tabPanel("Step 6: Plot Tree", icon = icon("chart-line"), ui_step5()),
  tabPanel("Step 7: Start Over", icon = icon("rotate-right"), ui_step7())
)

# ============ SERVER MODULES ============


# Server logic for Step 1
server_step1 <- function(input, output, session, data) {
  # Matrix/tree sources: uploaded files, or packaged test data (inst/extdata)
  mat_in <- reactive(pick_matrix(input))
  tree_in <- reactive(pick_tree(input))
  # Tip labels of the current tree feed the outgroup selector
  tree_tips <- reactive({
    ti <- tree_in(); req(ti)
    tryCatch({
      tp <- ti$datapath
      if (identical(input$tree_format, "tnt")) {
        tmp <- tempfile(fileext = ".tre")
        SYNNER::convert_tnt_to_newick(tp, tmp); tp <- tmp
      }
      sort(ape::read.tree(tp)$tip.label)
    }, error = function(e) character())
  })
  observeEvent(tree_tips(), {
    updateSelectizeInput(session, "outgroup", choices = tree_tips(), selected = character(0), server = TRUE)
  })
  observeEvent(list(input$use_test_data, input$test_set), {
    if (!isTRUE(input$use_test_data)) return()
    updateRadioButtons(session, "format", selected = "phylip")
    updateRadioButtons(session, "tree_format", selected = "newick")
  })
  
  # Native optimization: needs ONLY the matrix and the tree (no TNT files/script/log)
  observeEvent(input$run_native_btn, {
    if (is.null(mat_in()) || is.null(tree_in())) {
      data$step1_message <- "Please upload a matrix and a tree first."; return()
    }
    tryCatch({
      wd <- input$working_dir_step1
      tp <- tree_in()$datapath
      if (input$tree_format == "tnt") {
        tmp <- tempfile(fileext = ".tre")
        SYNNER::convert_tnt_to_newick(tp, tmp); tp <- tmp
      }
      og <- if (length(input$outgroup)) input$outgroup else NULL
      nat <- SYNNER::native_optimize(tp, mat_in()$datapath, input$native_ambig,
                                             as.numeric(input$native_base), outgroup = og)
      write.csv(nat$changes, file.path(wd, "native_synapomorphies.csv"), row.names = FALSE)
      ape::write.tree(nat$tree, file.path(wd, "native_tree_with_labels.tre"))
      track_file(data, file.path(wd, "native_synapomorphies.csv"))
      track_file(data, file.path(wd, "native_tree_with_labels.tre"))
      data$native_res <- nat
      data$orig_tree <- tp; data$orig_matrix <- mat_in()$datapath
      data$upload_directory <- wd
      updateTextInput(session, "plot_tree_file", value = "native_tree_with_labels.tre")
      updateTextInput(session, "plot_synapo_file", value = "native_synapomorphies.csv")
      data$step1_message <- paste0("Native MP optimization complete (no TNT used).\n",
        if (!is.null(og)) paste0("Tree rooted on outgroup: ", paste(og, collapse = ", "), "\n") else "",
        nrow(nat$changes), " changes; tree length = ", sum(nat$lengths),
        "\nWritten to ", wd, ":\n  native_synapomorphies.csv\n  native_tree_with_labels.tre\n",
        "Go to Step 2 to trace characters, or Step 6 to plot.")
    }, error = function(e) data$step1_message <- paste("Native error:", e$message))
  })

  toggle_tnt_tabs <- function(method) {
    for (t in c("Step 3: Script", "Step 4: Run TNT", "Step 5: Parse Results")) {
      if (method == "native") hideTab("nav", t) else showTab("nav", t)
    }
  }
  session$onFlushed(function() toggle_tnt_tabs(shiny::isolate(input$opt_method)), once = TRUE)
  observeEvent(input$opt_method, toggle_tnt_tabs(input$opt_method), ignoreInit = TRUE)

  observeEvent(input$use_current_dir_step1, {
    updateTextInput(session, "working_dir_step1", value = initial_wd)
  })
  
  # Use temporary directory
  observeEvent(input$use_temp_dir_step1, {
    updateTextInput(session, "working_dir_step1", value = tempdir())
  })
  
  observeEvent(input$create_files, {
    req(mat_in(), tree_in(), input$working_dir_step1)
    
    data$step1_message <- "Processing..."
    
    tryCatch({
      # CAPTURE THE DIRECTORY FROM STEP 1
      data$upload_directory <- input$working_dir_step1
      
      # Process matrix file based on format
      matrix_path_output <- file.path(input$working_dir_step1, input$output_matrix_name)
      
      if (input$format == "tnt") {
        file.copy(mat_in()$datapath, matrix_path_output, overwrite = TRUE)
        data$step1_message <- "TNT matrix file copied (no conversion needed)...\n"
      } else {
        data$step1_message <- "Processing Phylip matrix...\n"
      }
      
      # Process tree file based on format
      tree_path_to_use <- tree_in()$datapath
      tree_path_output <- file.path(input$working_dir_step1, input$output_tree_name)
      
      if (input$tree_format == "tnt") {
        data$step1_message <- paste0(data$step1_message, "Converting TNT tree to Newick format...\n")
        
        temp_newick <- tempfile(fileext = ".tre")
        SYNNER::convert_tnt_to_newick(tree_in()$datapath, temp_newick)
        tree_path_to_use <- temp_newick
        file.copy(tree_in()$datapath, tree_path_output, overwrite = TRUE)
        
        data$step1_message <- paste0(data$step1_message, "✅ TNT tree converted and saved\n")
      } else {
        data$step1_message <- paste0(data$step1_message, "Processing Newick tree...\n")
      }
      
      tree <- read.tree(tree_path_to_use)
      og <- if (length(input$outgroup)) input$outgroup[1] else NULL
      og_note <- ""
      if (!is.null(og)) {
        # Re-root on the outgroup; the re-rooted tree is also saved so that Step 5 can transfer node labels onto it
        tree <- SYNNER::set_outgroup(tree, og)
        rooted_path <- file.path(input$working_dir_step1, "tree_rooted.tre")
        ape::write.tree(tree, rooted_path)
        track_file(data, rooted_path)
        tree_path_to_use <- rooted_path
        updateTextInput(session, "ml_tree_file", value = "tree_rooted.tre")
        og_note <- paste0("\nTree re-rooted on outgroup '", og, "' (saved as tree_rooted.tre; it is first in the TNT matrix)",
                          if (length(input$outgroup) > 1) "\nNote: TNT uses a single outgroup; only the first selected taxon was used." else "")
      }
      data$orig_tree <- tree_path_to_use
      data$orig_matrix <- mat_in()$datapath
      
      if (input$format != "tnt" || !is.null(og)) {
        result <- SYNNER::create_tnt_files(mat_in()$datapath, tree, 
                                           NULL, NULL, input$format, outgroup = og)
        data$char_block <- result$char_block
        data$tree_block <- result$tree_block
        writeLines(data$char_block, matrix_path_output)
      } else {
        data$char_block <- readLines(matrix_path_output)
      }
      
      if (input$tree_format == "newick" || !is.null(og)) {
        result <- SYNNER::create_tnt_files(mat_in()$datapath, tree, 
                                           NULL, NULL, input$format, outgroup = og)
        data$tree_block <- result$tree_block
        writeLines(data$tree_block, tree_path_output)
      } else {
        data$tree_block <- readLines(tree_path_output)
      }
      
      data$step1_complete <- TRUE
      data$matrix_path <- matrix_path_output
      data$tree_path <- tree_path_output
      
      conversion_notes <- og_note
      if (input$format == "tnt" && is.null(og)) {
        conversion_notes <- paste0(conversion_notes, "\n(Matrix kept in TNT format)")
      }
      if (input$tree_format == "tnt") {
        conversion_notes <- paste0(conversion_notes, "\n(Tree kept in TNT format)")
      }
      
      data$step1_message <- paste0("✅ Files processed successfully", conversion_notes, "\n",
                                   "Matrix saved to: ", matrix_path_output, "\n",
                                   "Tree saved to: ", tree_path_output)
      
    }, error = function(e) {
      data$step1_message <- paste("❌ Error:", e$message)
    })
  })
  
  output$status_step1 <- renderText({ data$step1_message })
  
  output$file_info <- renderText({
    req(data$step1_complete)
    if (length(data$char_block) >= 2) {
      info_line <- data$char_block[2]
      info <- strsplit(info_line, "\\s+")[[1]]
      if (length(info) >= 2) {
        return(paste0("Characters: ", info[1], "\nTaxa: ", info[2]))
      }
    }
    return("File information processed")
  })
}

# Server logic for Step 3 - Script
server_step2 <- function(input, output, session, data) {
  
  observeEvent(input$generate_script, {
    req(working_dir_all(input))
    
    data$step2_message <- "Generating..."
    
    tryCatch({
      script <- paste0("macro= ;
log SYNNER-LOG.txt;
run ", input$custom_matrix_name, ";
run ", input$custom_tree_name, ";
colla 0;
nelsen;
taxname=;
apo [-;
ttags-;
ttags(;
naked-;
colla 0;
nelsen;
ttags);
tplot;
tsave *OUTPUT.tre;
save*;
tsave/;
tplot;
export - OUTPUT.nex; 
log/;
quit;
proc/;
")
      
      data$script_content <- script
      
      # Write script to working directory
      script_path <- file.path(working_dir_all(input), input$script_filename)
      writeLines(script, script_path)
      
      data$step2_complete <- TRUE
      data$script_path <- script_path
      data$step2_message <- paste0("✅ Script generated successfully\n",
                                   "Script saved to: ", basename(script_path))
      
    }, error = function(e) {
      data$step2_message <- paste("❌ Error:", e$message)
    })
  })
  
  output$status_step2 <- renderText({ data$step2_message })
  
  output$script_preview <- renderText({
    if (is.null(data$script_content)) return("Click 'Generate Script'")
    data$script_content
  })
  
  output$download_script <- downloadHandler(
    filename = function() input$script_filename,
    content = function(file) writeLines(data$script_content, file)
  )
}


####################################
# Server logic for Step 4 - Run TNT
server_step3 <- function(input, output, session, data) {
  
  observeEvent(input$run_tnt_btn, {
    req(input$tnt_path, input$run_script_name, working_dir_all(input))
    
    data$tnt_message <- "Executing TNT..."
    data$tnt_output <- "Starting TNT execution...\n"
    
    tryCatch({
      # Sanitize TNT path - remove quotes and normalize
      tnt_path_clean <- gsub('^"|"$', '', input$tnt_path)  # Remove surrounding quotes
      tnt_path_clean <- trimws(tnt_path_clean)  # Remove whitespace
      tnt_path_clean <- normalizePath(tnt_path_clean, mustWork = FALSE)  # Normalize slashes
      
      # Validate paths
      if (!file.exists(tnt_path_clean)) {
        stop(paste0("TNT executable not found at specified path: ", tnt_path_clean))
      }
      
      # Make executable on Unix-like systems
      if (.Platform$OS.type == "unix") {
        tryCatch({
          Sys.chmod(tnt_path_clean, mode = "0755")
        }, error = function(e) {
          # Silently continue if chmod fails
        })
      }
      
      script_path <- file.path(working_dir_all(input), input$run_script_name)
      if (!file.exists(script_path)) {
        stop("Script file not found in working directory")
      }
      
      # Run TNT
      data$tnt_output <- paste0(data$tnt_output, 
                                "Running: ", input$run_script_name, "\n",
                                "TNT executable: ", tnt_path_clean, "\n\n")
      
      exit_status <- SYNNER::run_tnt(
        tnt_path = tnt_path_clean,
        script_file = input$run_script_name,
        working_dir = working_dir_all(input)
      )
      
      if (exit_status == 0) {
        data$step3_complete <- TRUE
        for (f in c("SYNNER-LOG.txt", "OUTPUT.tre", "OUTPUT.nex"))      # TNT's own outputs
          if (file.exists(file.path(working_dir_all(input), f))) track_file(data, file.path(working_dir_all(input), f))
        data$tnt_message <- "✅ TNT executed successfully"
        data$tnt_output <- paste0(data$tnt_output, 
                                  "Exit status: ", exit_status, "\n",
                                  "Execution completed successfully!\n\n",
                                  "Check your working directory for output files:\n",
                                  "- SYNNER-LOG.txt\n",
                                  "- OUTPUT.tre\n",
                                  "- OUTPUT.nex")
      } else {
        data$tnt_message <- paste("⚠️ TNT exited with status:", exit_status)
        data$tnt_output <- paste0(data$tnt_output, 
                                  "Exit status: ", exit_status, "\n",
                                  "Check the log file for details.")
      }
      
    }, error = function(e) {
      data$tnt_message <- paste("❌ Error:", e$message)
      data$tnt_output <- paste0(data$tnt_output, "\nERROR: ", e$message)
    })
  })
  
  observeEvent(input$clear_output, {
    data$tnt_output <- ""
  })
  
  output$tnt_status <- renderText({ data$tnt_message })
  output$tnt_output <- renderText({ data$tnt_output })
  output$tnt_complete <- reactive({ data$step3_complete })
  outputOptions(output, "tnt_complete", suspendWhenHidden = FALSE)
  
  output$download_log <- downloadHandler(
    filename = "SYNNER-LOG.txt",
    content = function(file) {
      log_path <- file.path(working_dir_all(input), "SYNNER-LOG.txt")
      if (file.exists(log_path)) {
        file.copy(log_path, file)
      }
    }
  )
  
  output$download_results <- downloadHandler(
    filename = "TNT_results.zip",
    content = function(file) {
      files <- c(
        file.path(working_dir_all(input), "OUTPUT.tre"),
        file.path(working_dir_all(input), "OUTPUT.nex"),
        file.path(working_dir_all(input), "SYNNER-LOG.txt")
      )
      files <- files[file.exists(files)]
      zip(file, files)
    }
  )
}

###
# Server logic for Step 5 - Parse Synapomorphies
server_step4 <- function(input, output, session, data) {
  
  observeEvent(input$parse_synapo, {
    req(input$log_file_name, working_dir_all(input))
    
    data$step4_message <- "Parsing synapomorphies..."
    
    tryCatch({
      log_path <- file.path(working_dir_all(input), input$log_file_name)
      
      if (!file.exists(log_path)) {
        stop("Log file not found at specified path")
      }
      
      lines <- readLines(log_path)
      start_line <- grep("Synapomorphies common to 1 trees", lines)
      end_line <- grep("Naked is OFF", lines)
      
      if (length(start_line) == 0 || length(end_line) == 0) {
        stop("Could not find required sections in the file. Make sure TNT execution completed successfully.")
      }
      
      relevant_lines <- lines[(start_line + 1):(end_line - 1)]
      relevant_lines <- trimws(relevant_lines)
      
      current_species <- NA
      results <- list()
      
      for (line in relevant_lines) {
        if (grepl(":$", line) && !grepl("All trees:", line)) {
          current_species <- gsub(" :", "", line)
        } else if (grepl("Char\\.", line)) {
          results[[length(results) + 1]] <- list(Species = current_species, Line = line)
        }
      }
      
      df <- data.frame(
        Species = sapply(results, `[[`, "Species"),
        Line = sapply(results, `[[`, "Line"),
        stringsAsFactors = FALSE
      )
      
      matches <- regmatches(df$Line, regexec("Char\\. (\\d+): (\\d+) --> (\\d+)", df$Line))
      
      data$synapo_df <- data.frame(
        Species = df$Species,
        Character = as.integer(sapply(matches, function(x) if(length(x) > 1) x[2] else NA)),
        State_From = as.integer(sapply(matches, function(x) if(length(x) > 1) x[3] else NA)),
        State_To = as.integer(sapply(matches, function(x) if(length(x) > 1) x[4] else NA)),
        stringsAsFactors = FALSE
      )
      
      data$step4_complete <- TRUE
      
      tryCatch({
        csv_path <- file.path(working_dir_all(input), "synapomorphies.csv")
        write.csv(data$synapo_df, csv_path, row.names = FALSE)
        data$synapo_csv_path <- csv_path
        updateTextInput(session, "plot_synapo_file", value = basename(csv_path))   # Step 6 must read THIS run's table, not an earlier native one
        
        data$step4_message <- paste0("✅ Synapomorphies parsed successfully\n",
                                     "Total records: ", nrow(data$synapo_df), "\n",
                                     "Unique species: ", length(unique(data$synapo_df$Species)), "\n",
                                     "CSV saved to: ", basename(csv_path))
      }, error = function(e_csv) {
        data$step4_message <- paste0("✅ Synapomorphies parsed successfully\n",
                                     "Total records: ", nrow(data$synapo_df), "\n",
                                     "Unique species: ", length(unique(data$synapo_df$Species)), "\n",
                                     "⚠️ Warning: Could not auto-save CSV: ", e_csv$message)
      })
      
    }, error = function(e) {
      data$step4_message <- paste("❌ Error:", e$message)
    })
  })
  
  output$status_step4 <- renderText({ data$step4_message })
  
  output$synapo_summary <- renderText({
    req(data$synapo_df)
    paste0(
      "Total synapomorphies: ", nrow(data$synapo_df), "\n",
      "Unique species: ", length(unique(data$synapo_df$Species)), "\n",
      "Character range: ", min(data$synapo_df$Character, na.rm = TRUE), 
      " - ", max(data$synapo_df$Character, na.rm = TRUE)
    )
  })
  
  output$synapo_table <- renderTable({
    req(data$synapo_df)
    head(data$synapo_df, 50)
  })
  
  output$download_synapo_csv <- downloadHandler(
    filename = "synapomorphies.csv",
    content = function(file) {
      req(data$synapo_df)
      write.csv(data$synapo_df, file, row.names = FALSE)
    }
  )
  
  output$download_synapo_tsv <- downloadHandler(
    filename = "synapomorphies.tsv",
    content = function(file) {
      req(data$synapo_df)
      write.table(data$synapo_df, file, sep = "\t", row.names = FALSE, quote = FALSE)
    }
  )
  
  # MERGED TREE PROCESSING BUTTON
  observeEvent(input$tree_processing, {
    req(data$synapo_df, working_dir_all(input))
    
    data$step4_message <- paste0(data$step4_message, "\n\n--- Tree Processing Started ---\n")
    
    # Step 1: Adjust node numbers
    tryCatch({
      data$step4_message <- paste0(data$step4_message, "Adjusting node labels...\n")
      data$synapo_df <- SYNNER::adjust_node_numbers(data$synapo_df)
      data$step4_message <- paste0(data$step4_message, "✅ Node labels adjusted\n")
    }, error = function(e) {
      data$step4_message <- paste0(data$step4_message, "❌ Error adjusting nodes: ", e$message, "\n")
      return()
    })
    
    # Step 2: Clean tagged tree
    tryCatch({
      data$step4_message <- paste0(data$step4_message, "Cleaning tagged tree...\n")
      nexus_path <- file.path(working_dir_all(input), input$nexus_file_name)
      output_path <- file.path(working_dir_all(input), input$output_tree_name_step4)
      
      if (!file.exists(nexus_path)) {
        stop("Nexus file not found")
      }
      
      SYNNER::clean_tagged_tree(nexus_path, output_path)
      data$cleaned_tree_path <- output_path
      data$step4_message <- paste0(data$step4_message, "✅ Tagged tree cleaned: ", basename(output_path), "\n")
    }, error = function(e) {
      data$step4_message <- paste0(data$step4_message, "❌ Error cleaning tree: ", e$message, "\n")
      return()
    })
    
    # Step 3: Process tree with values
    tryCatch({
      data$step4_message <- paste0(data$step4_message, "Processing tree with values...\n")
      tree_mod_path <- file.path(working_dir_all(input), input$output_tree_name_step4)
      output_tree_path <- file.path(working_dir_all(input), input$final_tree_output)
      
      if (!file.exists(tree_mod_path)) {
        stop("Modified tree file not found")
      }
      
      newick_output <- SYNNER::process_tree_file(
        input_file = tree_mod_path,
        output_file = output_tree_path,
        include_tip_values = input$include_tip_vals
      )
      
      data$processed_tree_path <- output_tree_path
      updateTextInput(session, "plot_tree_file", value = input$final_tree_output)  # Step 6 must read THIS run's tree, not an earlier native one
      data$step4_message <- paste0(data$step4_message, "✅ Tree processed: ", basename(output_tree_path), "\n")
    }, error = function(e) {
      data$step4_message <- paste0(data$step4_message, "❌ Error processing tree: ", e$message, "\n")
      return()
    })
    
    # Step 4: Transfer node labels (optional - only if ML tree exists)
    ml_tree_path <- file.path(working_dir_all(input), input$ml_tree_file)
    if (file.exists(ml_tree_path)) {
      tryCatch({
        data$step4_message <- paste0(data$step4_message, "Transferring node labels to ML tree...\n")
        tnt_tree_path <- file.path(working_dir_all(input), input$final_tree_output)
        output_ml_path <- file.path(working_dir_all(input), input$final_ml_tree_output)
        
        if (!file.exists(tnt_tree_path)) {
          stop("TNT tree file not found")
        }
        
        tree_ml <- ape::read.tree(ml_tree_path)
        tree_tnt <- ape::read.tree(tnt_tree_path)
        
        node_mapping <- SYNNER::compare_tree_nodes(tree_ml, tree_tnt)
        tree_ml_labeled <- SYNNER::transfer_node_labels(tree_ml, node_mapping)
        
        ape::write.tree(tree_ml_labeled, output_ml_path)
        
        data$ml_tree_labeled_path <- output_ml_path
        data$tnt_res_df <- list(changes = data$synapo_df, tree = tree_ml_labeled)
        data$step4_message <- paste0(data$step4_message, "✅ Node labels transferred: ", basename(output_ml_path), "\n")
      }, error = function(e) {
        data$step4_message <- paste0(data$step4_message, "⚠️ ML tree processing skipped: ", e$message, "\n")
      })
    } else {
      data$step4_message <- paste0(data$step4_message, "ℹ️ ML tree file not found - skipping label transfer\n")
    }
    
    data$step4_message <- paste0(data$step4_message, "\n✅ Tree Processing Complete!\n")
  })
  
  output$download_cleaned_tree <- downloadHandler(
    filename = function() input$output_tree_name_step4,
    content = function(file) {
      req(data$cleaned_tree_path)
      if (file.exists(data$cleaned_tree_path)) {
        file.copy(data$cleaned_tree_path, file)
      }
    }
  )
  
  output$download_processed_tree <- downloadHandler(
    filename = function() input$final_tree_output,
    content = function(file) {
      req(data$processed_tree_path)
      if (file.exists(data$processed_tree_path)) {
        file.copy(data$processed_tree_path, file)
      }
    }
  )
  
  output$download_ml_tree <- downloadHandler(
    filename = function() input$final_ml_tree_output,
    content = function(file) {
      req(data$ml_tree_labeled_path)
      if (file.exists(data$ml_tree_labeled_path)) {
        file.copy(data$ml_tree_labeled_path, file)
      }
    }
  )
  
  # Preview tree with labels
  observeEvent(input$preview_tree, {
    req(working_dir_all(input))
    
    tryCatch({
      # Try to load the ML tree with labels first
      ml_tree_path <- file.path(working_dir_all(input), input$final_ml_tree_output)
      
      if (file.exists(ml_tree_path)) {
        data$preview_tree <- ape::read.tree(ml_tree_path)
        data$preview_tree_title <- "ML Tree with Node Labels"
        data$step4_message <- paste0(data$step4_message, "\n✅ Previewing ML tree with labels")
      } else {
        # Fall back to processed TNT tree
        tnt_tree_path <- file.path(working_dir_all(input), input$final_tree_output)
        if (file.exists(tnt_tree_path)) {
          data$preview_tree <- ape::read.tree(tnt_tree_path)
          data$preview_tree_title <- "Processed Tree with Node Labels"
          data$step4_message <- paste0(data$step4_message, "\n✅ Previewing processed tree with labels")
        } else {
          stop("No processed tree file found. Please run Tree Processing first.")
        }
      }
      
      data$preview_trigger <- runif(1)
      
    }, error = function(e) {
      data$step4_message <- paste0(data$step4_message, "\n❌ Preview error: ", e$message)
    })
  })
  
  output$tree_preview <- renderPlot({
    req(data$preview_trigger)
    req(data$preview_tree)
    
    plot(data$preview_tree, show.node.label = TRUE, cex = 0.8, 
         main = data$preview_tree_title)
  }, height = 600)
}

# Server logic for Step 6 - Plot Tree
server_step5 <- function(input, output, session, data) {
  
  # Generate plot
  observeEvent(input$generate_plot, {
    req(input$plot_tree_file, input$plot_synapo_file, working_dir_all(input))
    
    data$step5_message <- "Generating plot..."
    
    tryCatch({
      tree_path <- file.path(working_dir_all(input), input$plot_tree_file)
      synapo_path <- file.path(working_dir_all(input), input$plot_synapo_file)
      
      if (!file.exists(tree_path)) {
        stop("Tree file not found at specified path")
      }
      if (!file.exists(synapo_path)) {
        stop("Synapomorphies file not found at specified path")
      }
      
      tree <- ape::read.tree(tree_path)
      adjusted_df <- read.csv(synapo_path, stringsAsFactors = FALSE)
      csv_path <- file.path(working_dir_all(input), input$csv_output_name)
      
      result <- SYNNER::plot_tree_with_synapomorphies(
        tree = tree,
        adjusted_df = adjusted_df,
        species_col = "Species",
        output_csv = csv_path,
        branch_scaling_factor = input$branch_scaling,
        plot_width = input$plot_width,
        plot_height = input$plot_height,
        pdf_output = NULL,
        circle_size_factor = input$circle_size,
        label_offset = input$label_offset,
        circle_text_size_factor = input$circle_text_size,
        label_text_size_factor = input$label_text_size,
        tip_label_size_factor = input$tip_label_size,
        ladderize = input$ladderize_tree,
        extract_node = if(input$extract_node == "") NULL else input$extract_node,
        show_legend = input$show_legend,
        show_node_labels = isTRUE(input$show_node_labels),
        plot_title = input$plot_title,
        node_label_size_factor = if (is.null(input$node_label_size) || is.na(input$node_label_size)) 1 else input$node_label_size
      )
      
      data$current_tree <- tree
      data$current_adjusted_df <- adjusted_df
      data$plot_csv_path <- csv_path
      data$step5_complete <- TRUE
      data$plot_trigger <- runif(1)
      
      data$step5_message <- paste0("✅ Plot generated successfully\n",
                                   "Character types CSV saved to: ", basename(csv_path))
      
    }, error = function(e) {
      data$step5_message <- paste("❌ Error:", e$message)
    })
  })
  
  # The preview waits for a short pause in typing before it redraws the (slow) plot
  title_debounced <- shiny::debounce(shiny::reactive(input$plot_title), 600)
  
  # Render plot preview
  output$tree_plot <- renderPlot({
    req(data$plot_trigger)
    req(data$current_tree)
    req(data$current_adjusted_df)
    
    tryCatch({
      csv_path <- file.path(working_dir_all(input), input$csv_output_name)
      
      SYNNER::plot_tree_with_synapomorphies(
        tree = data$current_tree,
        adjusted_df = data$current_adjusted_df,
        species_col = "Species",
        output_csv = csv_path,
        branch_scaling_factor = input$branch_scaling,
        plot_width = input$plot_width,
        plot_height = input$plot_height,
        pdf_output = NULL,
        circle_size_factor = input$circle_size,
        label_offset = input$label_offset,
        circle_text_size_factor = input$circle_text_size,
        label_text_size_factor = input$label_text_size,
        tip_label_size_factor = input$tip_label_size,
        ladderize = input$ladderize_tree,
        extract_node = if(input$extract_node == "") NULL else input$extract_node,
        show_legend = input$show_legend,
        show_node_labels = isTRUE(input$show_node_labels),
        plot_title = title_debounced(),
        node_label_size_factor = if (is.null(input$node_label_size) || is.na(input$node_label_size)) 1 else input$node_label_size
      )
    }, error = function(e) {
      plot.new()
      text(0.5, 0.5, paste("Error generating plot:", e$message), col = "red")
    })
  }, width = function() input$plot_width * 96, 
  height = function() input$plot_height * 96,
  res = 96)
  
  output$status_step5 <- renderText({ data$step5_message })
  
  output$download_plot_pdf <- downloadHandler(
    filename = function() input$pdf_output_name,
    content = function(file) {
      req(data$current_tree)
      req(data$current_adjusted_df)
      
      tryCatch({
        csv_path <- file.path(working_dir_all(input), input$csv_output_name)
        
        SYNNER::plot_tree_with_synapomorphies(
          tree = data$current_tree,
          adjusted_df = data$current_adjusted_df,
          species_col = "Species",
          output_csv = csv_path,
          branch_scaling_factor = input$branch_scaling,
          plot_width = input$plot_width,
          plot_height = input$plot_height,
          pdf_output = file,
          circle_size_factor = input$circle_size,
          label_offset = input$label_offset,
          circle_text_size_factor = input$circle_text_size,
          label_text_size_factor = input$label_text_size,
          tip_label_size_factor = input$tip_label_size,
          ladderize = input$ladderize_tree,
          extract_node = if(input$extract_node == "") NULL else input$extract_node,
          show_legend = input$show_legend,
          show_node_labels = isTRUE(input$show_node_labels),
          plot_title = input$plot_title,
          node_label_size_factor = if (is.null(input$node_label_size) || is.na(input$node_label_size)) 1 else input$node_label_size
        )
      }, error = function(e) {
        stop(paste("Error generating PDF:", e$message))
      })
    }
  )
  
  output$download_char_csv <- downloadHandler(
    filename = function() input$csv_output_name,
    content = function(file) {
      req(data$plot_csv_path)
      if (file.exists(data$plot_csv_path)) {
        file.copy(data$plot_csv_path, file)
      }
    }
  )
}

server_step6 <- function(input, output, session, data, reset_data) {
  
  # Every file this session is known to have written (and that still exists)
  session_files <- function() {
    f <- c(shiny::isolate(data$created_files),
           shiny::isolate(data$matrix_path), shiny::isolate(data$tree_path), shiny::isolate(data$script_path),
           shiny::isolate(data$synapo_csv_path), shiny::isolate(data$cleaned_tree_path),
           shiny::isolate(data$processed_tree_path), shiny::isolate(data$ml_tree_labeled_path),
           shiny::isolate(data$plot_csv_path))
    f <- unique(normalizePath(as.character(f[!is.na(f) & nzchar(f)]), mustWork = FALSE))
    f[file.exists(f) & !dir.exists(f)]
  }
  
  # Ask for confirmation first (a reset cannot be undone)
  observeEvent(input$start_over_btn, {
    files <- if (isTRUE(input$reset_delete_files)) session_files() else character(0)
    showModal(modalDialog(
      title = "Start over?",
      p("All results and settings of this session will be cleared and the app returns to Step 1."),
      if (isTRUE(input$reset_delete_files)) {
        if (length(files)) tagList(p(strong(paste0("These ", length(files), " file(s) will be deleted:"))),
                                   tags$pre(paste(files, collapse = "\n")))
        else p("No files written by this session were found, so nothing will be deleted.")
      } else p("No files will be deleted."),
      footer = tagList(modalButton("Cancel"),
                       actionButton("confirm_start_over", "Yes, start over", class = "btn-danger")),
      easyClose = TRUE
    ))
  })
  
  observeEvent(input$confirm_start_over, {
    if (isTRUE(input$reset_delete_files)) {
      for (f in session_files()) try(file.remove(f), silent = TRUE)
    }
    reset_data()          # every shared value back to its start-up state
    removeModal()
    # A fresh page load resets what the server cannot reach: uploaded-file widgets,
    # every text/number box, hidden tabs, rendered outputs.
    if (is.function(session$reload)) session$reload()
  })
}

# Server logic for "Step 2: Matrix & Trace"
server_trace <- function(input, output, session) {
  `%||%` <- function(a, b) if (is.null(a) || (length(a) == 1 && is.na(a))) b else a
  NO_DATA <- "Load a matrix and a tree in Step 1 first (or tick \"Use packaged test data\")."

  base <- reactive(as.integer(input$trace_base %||% 0))
  # follow Step 1's numbering until the user changes it here
  observeEvent(input$native_base, updateRadioButtons(session, "trace_base", selected = input$native_base),
               ignoreInit = TRUE)

  # ---- data ---------------------------------------------------------------------------
  src_key <- reactive({ mi <- pick_matrix(input); if (is.null(mi)) NULL else paste(mi$datapath, mi$name, sep = "|") })
  orig_mm <- reactive({
    mi <- pick_matrix(input)
    validate(need(!is.null(mi), NO_DATA))
    SYNNER::read_morpho_matrix(mi$datapath)
  })
  # Edited copy of the matrix (NULL = no edits). It belongs to one source: a new source starts clean.
  edited <- reactiveVal(NULL)                  # list(src = source key, mm = edited matrix)
  history <- reactiveVal(list())               # earlier values of edited(), newest first (for Undo)
  pending_char <- reactiveVal(NULL)            # character to select after an add/remove
  mm <- reactive({
    ed <- edited(); k <- src_key()
    if (!is.null(ed) && !is.null(k) && identical(ed$src, k)) ed$mm else orig_mm()
  })
  is_edited <- reactive({ ed <- edited(); !is.null(ed) && identical(ed$src, src_key()) })
  marked <- reactiveVal(integer())             # characters (positions) multi-selected in Edit mode
  anchor <- reactiveVal(NULL)                  # start of a Shift-click range
  clear_marked <- function() { marked(integer()); anchor(NULL) }
  observeEvent(src_key(), { edited(NULL); history(list()); clear_marked() }, ignoreNULL = FALSE, ignoreInit = TRUE)
  apply_edit <- function(f) {                  # f: matrix -> changed matrix (may stop with a message)
    new <- f(mm())
    history(c(list(edited()), utils::head(history(), 19)))
    edited(list(src = src_key(), mm = new))
  }
  edit_error <- function(e) showNotification(conditionMessage(e), type = "error")
  outgroup <- reactive({
    og <- input$outgroup
    if (identical(input$opt_method, "tnt") && length(og) > 1) og <- og[1]   # TNT: one outgroup taxon
    if (length(og)) og else NULL
  })
  setup <- reactive({
    m <- mm(); ti <- pick_tree(input)
    validate(need(!is.null(ti), NO_DATA))
    tp <- ti$datapath
    if (identical(input$tree_format, "tnt")) {
      tmp <- tempfile(fileext = ".tre"); SYNNER::convert_tnt_to_newick(tp, tmp); tp <- tmp
    }
    SYNNER::trace_setup(tp, m, outgroup = outgroup(), char_base = base())
  })
  output$trace_source <- renderUI({
    mi <- pick_matrix(input); ti <- pick_tree(input)
    if (is.null(mi) || is.null(ti)) return(helpText(NO_DATA))
    helpText(HTML(paste0("Matrix: <b>", mi$name, "</b>", if (is_edited()) " (edited)" else "", "<br>Tree: <b>", ti$name, "</b><br>Root: ",
                         if (length(outgroup())) paste0("outgroup <b>", paste(outgroup(), collapse = ", "), "</b>")
                         else "tree as given")))
  })

  # ---- character selector ----------------------------------------------------------------
  prev_base <- reactiveVal(0L)
  observe({                                   # bounds follow the matrix size and the numbering
    n <- tryCatch(mm()$n_chars, error = function(e) NULL); req(n)
    b <- base()
    ob <- isolate(prev_base())                # numbering used so far (isolated: must not re-trigger this observer)
    cur <- isolate(input$trace_char) %||% ob
    pw <- isolate(pending_char())              # selection requested by an add/remove
    if (!is.null(pw)) { cur <- pw; pending_char(NULL) }
    idx <- min(max(round(cur - ob + 1), 1), n)             # same character, new numbering
    updateNumericInput(session, "trace_char", value = idx + b - 1, min = b, max = b + n - 1)
    prev_base(b)
  })
  step_char <- function(delta) {
    n <- mm()$n_chars; b <- base(); cur <- isolate(input$trace_char) %||% b
    updateNumericInput(session, "trace_char", value = min(max(cur + delta, b), b + n - 1))
  }
  observeEvent(input$trace_prev, step_char(-1))
  observeEvent(input$trace_next, step_char(1))
  observeEvent(input$matrix_char_click, updateNumericInput(session, "trace_char", value = input$matrix_char_click))
  cur_char <- reactive({
    x <- input$trace_char; n <- mm()$n_chars; b <- base()
    req(!is.null(x), !is.na(x), x == round(x), x >= b, x <= b + n - 1)
    as.integer(x)
  })

  # ---- matrix view (toggle, window of characters, click to select) ---------------------------
  observeEvent(input$toggle_matrix, {
    shown <- input$toggle_matrix %% 2 == 0
    updateActionButton(session, "toggle_matrix",
                       label = if (shown) "Hide phenotypic matrix" else "Show phenotypic matrix",
                       icon = icon(if (shown) "eye-slash" else "eye"))
  }, ignoreInit = TRUE)

  block <- reactive(as.integer(input$matrix_block %||% 50))
  start <- reactiveVal(1L)                    # first character (position) shown in the matrix
  sel_idx <- reactive({ x <- input$trace_char; if (is.null(x) || is.na(x)) NA_integer_ else as.integer(round(x)) - base() + 1L })
  observeEvent(list(sel_idx(), block(), mm()), {   # keep the selected column inside the window
    n <- mm()$n_chars; bl <- block(); i <- sel_idx(); s <- isolate(start())
    if (!is.na(i) && i >= 1 && i <= n) { if (i < s || i >= s + bl) start(as.integer(floor((i - 1) / bl) * bl + 1)) }
    else if (s > n) start(1L)
  })
  observeEvent(input$matrix_prev, start(max(1L, start() - block())))
  observeEvent(input$matrix_next, start(as.integer(min(start() + block(), floor((mm()$n_chars - 1) / block()) * block() + 1))))

  matrix_tab <- reactive(SYNNER::format_matrix_table(mm(), base()))
  output$matrix_range <- renderText({
    tab <- matrix_tab(); s <- start(); e <- min(ncol(tab), s + block() - 1)
    paste0(nrow(tab), " taxa x ", ncol(tab), " characters. Showing characters ",
           colnames(tab)[s], " to ", colnames(tab)[e], ".")
  })
  output$matrix_table <- renderUI({
    tab <- matrix_tab(); s <- min(start(), ncol(tab)); idx <- s:min(ncol(tab), s + block() - 1)
    m <- mm(); cn <- m$char_names
    matrix_table_html(tab, idx, isTRUE(input$matrix_color),
                      char_names = if (length(cn) == ncol(tab)) cn[idx] else NULL,
                      edited = if (!is.null(m$edited) && ncol(m$edited) == ncol(tab)) m$edited[, idx, drop = FALSE] else NULL,
                      editable = isTRUE(input$edit_mode))
  })
  output$matrix_sel_style <- renderUI({       # highlight the traced column without redrawing the table
    x <- tryCatch(cur_char(), error = function(e) NULL)
    m <- marked()
    if (length(m)) x <- m - 1L + base()       # a multi-selection replaces the single highlight
    req(length(x))
    tagList(tags$span(id = "synner-cols", `data-cols` = paste(x, collapse = ",")),
    tags$style(HTML(paste(sprintf(paste0(
      ".synner-matrix thead th[data-c='%1$d']{background:#f39c12;color:#fff}",
      ".synner-matrix td[data-c='%1$d']{box-shadow:inset 2px 0 0 #f39c12,inset -2px 0 0 #f39c12}"), x),
      collapse = ""))))
  })

  # ---- trace -------------------------------------------------------------------------------
  state_label <- function(s, tr) {              # "1" or "1 (name)" when the state has a name
    nm <- unname(tr$state_names[as.character(s)])
    if (length(nm) == 1 && !is.na(nm) && nzchar(nm)) paste0(s, " (", nm, ")") else as.character(s)
  }
  trace_res <- reactive(SYNNER::trace_character(setup(), cur_char(), input$trace_mode %||% "all"))
  draw_trace <- function(tr, label_size = NULL) {
    SYNNER::plot_character_trace(tr,
      branch_colors = isTRUE(input$trace_branch_colors), show_changes = isTRUE(input$trace_show_changes),
      show_node_ids = isTRUE(input$trace_node_ids), show_tip_states = isTRUE(input$trace_tip_states),
      ladderize = isTRUE(input$trace_ladderize),
      tip_label_size = input$trace_label_size %||% 1, node_size = input$trace_node_size %||% 1)
  }
  output$trace_plot <- renderPlot({ draw_trace(trace_res()) },
    height = function() {
      nt <- tryCatch(length(setup()$tree$tip.label), error = function(e) 14L)
      max(480, 22 * nt + 170)
    }, res = 96)

  output$trace_info <- renderText({
    tr <- trace_res()
    if (!length(tr$univ)) return(paste0("Character ", tr$character, if (nzchar(tr$char_name %||% "")) paste0(": ", tr$char_name),
                                        " is not scored in any taxon."))
    nt <- length(tr$tree$tip.label)
    idx <- function(v) if (is.na(v)) "n/a" else formatC(v, format = "f", digits = 3)
    paste0("Character ", tr$character, if (nzchar(tr$char_name %||% "")) paste0(": ", tr$char_name),
           "   |   states: ", paste(vapply(tr$univ, state_label, "", tr = tr), collapse = ", "),
           "   |   steps (tree length): ", tr$length, "\n",
           "CI = ", idx(tr$ci), "   RI = ", idx(tr$ri), "   |   scored in ", sum(!tr$missing), " of ", nt, " taxa",
           if (any(tr$polymorphic)) paste0(" (", sum(tr$polymorphic), " polymorphic)") else "",
           if (tr$mode == "all") paste0("\nAmbiguous internal nodes: ", tr$n_ambiguous) else "")
  })
  output$trace_changes_title <- renderUI({
    tr <- trace_res()
    h5(strong(if (tr$mode == "all") "Changes that occur in every most-parsimonious reconstruction"
              else paste0("Changes under ", toupper(tr$mode), " (one most-parsimonious reconstruction)")),
       " - the branch is named by the node or taxon below it")
  })
  output$trace_changes <- renderTable({
    ch <- trace_res()$changes
    if (!nrow(ch)) return(data.frame(Note = "No changes to report for this character."))
    ch[[2]] <- unname(vapply(ch[[2]], state_label, "", tr = trace_res()))
    ch[[3]] <- unname(vapply(ch[[3]], state_label, "", tr = trace_res()))
    names(ch) <- c("Branch (node below)", "From", "To"); ch
  }, striped = TRUE, spacing = "xs")

  # ---- editing (Edit mode) -------------------------------------------------------------------
  sel_pos <- function() {                        # selected character as a position 1..n (NA if none)
    k <- sel_idx(); n <- mm()$n_chars
    if (is.na(k) || k < 1 || k > n) NA_integer_ else as.integer(k)
  }
  output$edit_status <- renderText({
    m <- tryCatch(mm(), error = function(e) NULL)
    if (is.null(m)) return("")
    if (is_edited()) paste0("Edited matrix in use: ", sum(m$edited), " cell(s) changed or added, ", m$n_chars, " characters.")
    else "Original matrix (no edits)."
  })
  # a state typed on the selected cells of the matrix window (Edit mode): one Undo step for all of them
  observeEvent(input$matrix_cells_set, {
    if (!isTRUE(input$edit_mode)) return()
    cl <- input$matrix_cells_set; m <- mm()
    t <- as.integer(unlist(cl$t)); k <- as.integer(unlist(cl$c)) - base() + 1L
    if (!length(t) || length(t) != length(k) || anyNA(t) || anyNA(k) ||
        any(k < 1 | k > m$n_chars | t < 1 | t > length(m$taxa))) return()
    tryCatch(apply_edit(function(x) {
      for (j in unique(k)) x <- SYNNER::matrix_set_state(x, t[k == j], j, cl$v)
      x
    }), error = edit_error)
  })

  # several characters at once
  selected_set <- function() {                  # the multi-selection, else the traced character
    m <- marked(); m <- m[m <= mm()$n_chars]
    if (length(m)) m else { k <- sel_pos(); if (is.na(k)) integer() else k }
  }
  numbers_text <- function(pos) {               # c(1,2,3,7) -> "0-2, 6" in the displayed numbering
    x <- sort(pos) - 1L + base()
    runs <- split(x, cumsum(c(TRUE, diff(x) != 1)))
    paste(vapply(runs, function(r) paste(unique(range(r)), collapse = "-"), ""), collapse = ", ")
  }
  observeEvent(input$matrix_char_select, {
    if (!isTRUE(input$edit_mode)) return()
    s <- input$matrix_char_select; n <- mm()$n_chars
    k <- as.integer(s$c) - base() + 1L
    if (is.na(k) || k < 1 || k > n) return()
    from <- anchor() %||% sel_pos()
    if (isTRUE(s$range) && !is.na(from) && from <= n) {
      span <- seq.int(from, k)
      marked(sort(unique(if (isTRUE(s$toggle)) c(marked(), span) else span)))
    } else if (isTRUE(s$toggle)) {
      cur <- selected_set()
      marked(if (k %in% cur) setdiff(cur, k) else sort(c(cur, k)))
      anchor(k)
    } else { marked(integer()); anchor(k) }     # plain header click: back to one character
  })
  observeEvent(input$edit_clear_sel, clear_marked())
  observeEvent(input$edit_mode, if (!isTRUE(input$edit_mode)) clear_marked())
  output$edit_selection <- renderText({
    s <- selected_set()
    if (!length(s)) return("No character selected.")
    paste0(length(s), if (length(s) == 1) " character" else " characters", " selected: ", numbers_text(s))
  })
  taxa_names <- reactive(mm()$taxa)
  observe(updateSelectizeInput(session, "edit_bulk_taxa", choices = taxa_names(),
                               selected = intersect(isolate(input$edit_bulk_taxa), taxa_names())))
  observeEvent(input$edit_bulk_apply, {
    if (!isTRUE(input$edit_mode)) return()
    k <- selected_set()
    if (!length(k)) return(showNotification("Select at least one character first.", type = "error"))
    taxa <- if (length(input$edit_bulk_taxa)) input$edit_bulk_taxa else mm()$taxa
    tryCatch(apply_edit(function(m) SYNNER::matrix_set_state(m, taxa, k, input$edit_bulk_state)),
             error = edit_error)
  })

  # add / remove characters
  observeEvent(input$edit_add, {
    s <- selected_set(); k <- if (length(s)) max(s) else mm()$n_chars
    tryCatch({
      apply_edit(function(m) SYNNER::matrix_add_character(m, after = k, state = input$edit_new_state))
      pending_char(k + base())                   # the new character sits at position k + 1
      clear_marked()
    }, error = edit_error)
  })
  to_remove <- reactiveVal(integer())           # fixed when the confirmation opens
  observeEvent(input$edit_remove, {
    k <- selected_set()
    if (!length(k)) return(showNotification("Select a character first.", type = "error"))
    if (length(k) >= mm()$n_chars)
      return(showNotification("At least one character must remain.", type = "error"))
    to_remove(k)
    showModal(modalDialog(
      title = if (length(k) == 1) "Remove character?" else paste0("Remove ", length(k), " characters?"),
      paste0("Remove character", if (length(k) > 1) "s", " ", numbers_text(k),
             " from the matrix? Later characters are renumbered. You can undo this."),
      footer = tagList(modalButton("Cancel"), actionButton("edit_remove_ok", "Remove", class = "btn-danger")),
      easyClose = TRUE))
  })
  observeEvent(input$edit_remove_ok, {
    k <- to_remove(); req(length(k))
    tryCatch({
      apply_edit(function(m) SYNNER::matrix_remove_character(m, k))
      pending_char(min(min(k), mm()$n_chars) - 1L + base())
      clear_marked(); to_remove(integer())
    }, error = edit_error)
    removeModal()
  })

  # names of the selected character and of its states
  observeEvent(list(sel_idx(), mm(), input$edit_state_pick), {
    m <- mm(); k <- sel_pos(); req(k)
    cn <- m$char_names; sn <- m$state_names
    updateTextInput(session, "edit_char_name", value = if (length(cn) >= k && !is.na(cn[k])) cn[k] else "")
    v <- if (length(sn) >= k) unname(sn[[k]][input$edit_state_pick %||% "0"]) else character()
    updateTextInput(session, "edit_state_name", value = if (length(v) == 1 && !is.na(v)) v else "")
  })
  observeEvent(input$edit_char_name_save, {
    k <- sel_pos(); req(k)
    tryCatch(apply_edit(function(m) SYNNER::matrix_set_char_name(m, k, input$edit_char_name)),
             error = edit_error)
  })
  observeEvent(input$edit_state_name_save, {
    k <- sel_pos(); req(k)
    tryCatch(apply_edit(function(m) SYNNER::matrix_set_state_name(m, k, input$edit_state_pick,
                                                                         input$edit_state_name)),
             error = edit_error)
  })

  # import names saved earlier with "Export matrix data"
  observeEvent(input$names_import, {
    f <- input$names_import; req(f)
    rpt <- NULL
    ok <- tryCatch({
      apply_edit(function(m) { new <- SYNNER::matrix_import_names(m, f$datapath[1], char_base = base())
                               rpt <<- attr(new, "report"); attr(new, "report") <- NULL; new })
      TRUE
    }, error = function(e) { edit_error(e); FALSE })
    if (ok) showNotification(
      paste0("Imported ", rpt$characters, " character name(s) and ", rpt$states, " state name(s)",
             if (rpt$skipped) paste0("; ", rpt$skipped, " row(s) did not fit this matrix and were skipped") else "", "."),
      type = if (rpt$skipped) "warning" else "message", duration = 8)
  })

  # undo / reset
  observeEvent(input$edit_undo, {
    h <- history()
    if (!length(h)) return(showNotification("Nothing to undo.", type = "message"))
    edited(h[[1]]); history(h[-1]); clear_marked()
  })
  observeEvent(input$edit_reset, {
    if (!is_edited()) return()
    history(c(list(edited()), utils::head(history(), 19)))
    edited(NULL); clear_marked()
  })

  # ---- downloads of the matrix -----------------------------------------------------------------
  stem <- function() {
    mi <- pick_matrix(input); nm <- if (is.null(mi)) "matrix" else sub("\\.[^.]*$", "", mi$name)
    paste0(nm, if (is_edited()) "_edited" else "")
  }
  output$matrix_phy <- downloadHandler(
    filename = function() paste0(stem(), ".phy"),
    content = function(file) SYNNER::write_phylip_matrix(mm(), file))
  output$names_csv <- downloadHandler(
    filename = function() paste0(stem(), "_names.csv"),
    content = function(file) SYNNER::write_matrix_names(mm(), file, char_base = base()))

  # ---- downloads -----------------------------------------------------------------------------
  pdf_dims <- function() {
    nt <- length(setup()$tree$tip.label); d <- c(w = 11, h = max(7, 0.27 * nt + 3))
    if (isTRUE(input$trace_pdf_custom)) {          # user-chosen size, in inches
      w <- suppressWarnings(as.numeric(input$trace_pdf_width)); h <- suppressWarnings(as.numeric(input$trace_pdf_height))
      if (length(w) != 1 || is.na(w) || w < 1 || w > 200 || length(h) != 1 || is.na(h) || h < 1 || h > 200)
        stop("PDF width and height must be between 1 and 200 inches.")
      d <- c(w = w, h = h)
    }
    d
  }
  output$trace_pdf <- downloadHandler(
    filename = function() paste0("character_", cur_char(), "_trace.pdf"),
    content = function(file) {
      d <- pdf_dims(); grDevices::pdf(file, width = d[["w"]], height = d[["h"]]); on.exit(grDevices::dev.off())
      draw_trace(trace_res())
    })
  output$trace_pdf_all <- downloadHandler(
    filename = function() "characters_trace.pdf",
    content = function(file) {
      su <- setup(); mode <- input$trace_mode %||% "all"; b <- base(); n <- mm()$n_chars
      d <- pdf_dims(); grDevices::pdf(file, width = d[["w"]], height = d[["h"]]); on.exit(grDevices::dev.off())
      withProgress(message = "Tracing every character", value = 0, {
        for (k in seq_len(n)) {
          draw_trace(SYNNER::trace_character(su, k - 1 + b, mode))
          incProgress(1 / n)
        }
      })
    })
}

# HTML of the matrix window (taxa in rows, characters in columns, as in a matrix editor).
# Every header and cell carries data-c = its character number; a click on the wrapper sends it to
# the server as input$matrix_char_click.
matrix_table_html <- function(tab, idx, colored = FALSE, char_names = NULL, edited = NULL, editable = FALSE) {
  esc <- function(x) gsub("'", "&#39;", gsub(">", "&gt;", gsub("<", "&lt;", gsub("&", "&amp;", x, fixed = TRUE), fixed = TRUE), fixed = TRUE), fixed = TRUE)
  chars <- colnames(tab)[idx]
  ttl <- if (!is.null(char_names)) ifelse(nzchar(char_names), paste0(" title='", esc(char_names), "'"), "") else rep("", length(chars))
  head <- paste0("<th data-c='", chars, "'", ttl, ">", chars, "</th>", collapse = "")
  rows <- vapply(seq_len(nrow(tab)), function(i) {
    v <- tab[i, idx]
    cls <- ifelse(v == "?", "q", ifelse(v == "-", "g", ifelse(grepl("^\\[", v), "p", paste0("s", v))))
    if (!is.null(edited)) cls <- ifelse(edited[i, ], paste(cls, "e"), cls)
    paste0("<tr data-t='", i, "'><th class='tx'><span class='rn'>", i, "</span>", esc(gsub("_", " ", rownames(tab)[i])), "</th>",
           paste0("<td class='", cls, "' data-c='", chars, "'>", esc(v), "</td>", collapse = ""), "</tr>")
  }, "")
  HTML(paste0("<div class='synner-mx", if (editable) " editable", "' onclick=\"synnerClick(event)\"><table class='synner-matrix",
              if (colored) " colored", "'><thead><tr><th class='corner'>Taxon \\ Character</th>", head,
              "</tr></thead><tbody>", paste(rows, collapse = ""), "</tbody></table></div>"))
}


# ============ MAIN SERVER ============

# Remember a file this session wrote, so Step 7 (Start Over) can offer to delete it.
track_file <- function(data, path) {
  shiny::isolate(data$created_files <- unique(c(data$created_files, normalizePath(path, mustWork = FALSE))))
  invisible(path)
}

# Initial value of every shared field. Used at start-up AND by Step 7 (Start Over),
# so a reset can never leave a field behind that a fresh session would not have.
fresh_state <- function() list(
    char_block = NULL,
    tree_block = NULL,
    script_content = NULL,
    step1_complete = FALSE,
    step2_complete = FALSE,
    step3_complete = FALSE,
    step4_complete = FALSE,
    step1_message = "Upload files to begin",
    step2_message = "Complete Step 1 first",
    tnt_message = "Complete Steps 1 and 3 first",
    step4_message = "Complete Steps 1, 3 and 4 first",
    tnt_output = "",
    matrix_path = NULL,
    tree_path = NULL,
    script_path = NULL,
    synapo_df = NULL,
    cleaned_tree_path = NULL,
    processed_tree_path = NULL,
    ml_tree_labeled_path = NULL,
    step5_complete = FALSE,
    step5_message = "Complete Steps 1, 3, 4 and 5 first",
    plot_result = NULL,
    plot_pdf_path = NULL,
    plot_csv_path = NULL,
    plot_trigger = NULL,
    created_files = character(0),   # files written by this session (used by Start Over)
    upload_directory = initial_wd   # Initialize with the captured initial WD
  )

server <- function(input, output, session) {
  # Get the initial working directory that was set before launching the app
  # `initial_wd` (top of this file) = R working directory at launch, via shinyOptions(initial_wd = getwd())
  
  # Shared data across all steps
  data <- do.call(shiny::reactiveValues, fresh_state())
  
  # Clear every shared value back to its start-up state (see Step 7: Start Over)
  reset_data <- function() {
    shiny::isolate({
      for (n in names(shiny::reactiveValuesToList(data))) data[[n]] <- NULL   # drop anything added during the session
      st <- fresh_state()
      for (n in names(st)) data[[n]] <- st[[n]]
    })
  }
  
  # Initialize the working directory input (Step 1 only) on app startup
  observe({
    updateTextInput(session, "working_dir_step1", value = initial_wd)
  }, priority = 1000)  # High priority to run first
  
  # Call module servers
  server_step1(input, output, session, data)
  server_step2(input, output, session, data)
  server_step3(input, output, session, data)
  server_step4(input, output, session, data)
  server_step5(input, output, session, data)
  server_trace(input, output, session)
  server_step6(input, output, session, data, reset_data)
}

shinyApp(ui, server)
