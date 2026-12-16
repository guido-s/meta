# Core function to create forest plot
#
# Package: meta
# Author: Guido Schwarzer <guido.schwarzer@uniklinik-freiburg.de>
# License: GPL (>= 2)
#

calc_pooled_prefix_extra <- function(lines, pooled.cols, do.calc,
                                     leftcols, width.left.cols,
                                     colgap.left, colgap.studlab,
                                     pooled.labels, wcalc) {
  if (!do.calc || length(lines) == 0)
    return(unit(0, "mm"))
  first.pooled <- match(TRUE, leftcols %in% pooled.cols)
  prefix <-
    if (is.na(first.pooled))
      seq_along(leftcols)
    else if (first.pooled > 1)
      seq_len(first.pooled - 1)
    else
      integer(0)
  if (length(prefix) == 0)
    return(unit(0, "mm"))
  pooled.width <- wcalc(pooled.labels[lines])
  prefix.width <- width.left.cols[[prefix[1]]]
  if (length(prefix) > 1) {
    for (j in prefix[-1]) {
      prefix.width <-
        unit.c(prefix.width,
               if (leftcols[[j - 1]] == "col.studlab")
                 colgap.studlab
               else
                 colgap.left,
               width.left.cols[[j]])
    }
  }
  unit.pmax(unit(0, "mm"), pooled.width - sum(prefix.width))
}

split_lines <- function(x) {
  if (is.null(x) || x == "") character(0) else
    strsplit(x, "\n", fixed = TRUE)[[1]]
}

blank_labels <- function(x, lines, xpos, just, fontsize, fontface,
                         fontfamily) {
  for (i in lines)
    x$labels[[i]] <- tg("", xpos, just, fontsize, fontface, fontfamily)
  x
}

maxrow <- function(x) {
  if (all(is.na(x))) NA else max(x, na.rm = TRUE)
}

forest_meta_internal <- function(
    new, nrow, x1, spacing, spacing.main,
    bottom.rows, bottom.heights,
    top.depth.lines, bottom.depth.lines,
    yHeadadd,
    #
    cols, cols.new, newcols, by,
    #
    lsel, rsel,
    leftcols, leftcols.new,
    leftlabs, leftlabs.new,
    rightcols, rightcols.new,
    rightlabs, rightlabs.new,
    #
    label.e.attach, label.c.attach,
    col.label.e, col.label.c,
    just.label.e, just.label.c, just.addcols.left, just.addcols.right,
    #
    RoB.available, rob, col.rob, rob.attach,
    rob.categories, rob.symbols, rob.col,
    fs.rob.symbols, ff.rob.symbols,
    #
    clines, jama, col.jama.line, bmj, revman5,
    #
    ev.n.bin, m.s.n.cont, ev.n.prop, ev.t.inc,
    #
    fontfamily, fs.head, ff.head,
    #
    col.forest, col.lines, col.label, col.label.left, col.label.right,
    col.common, col.random, col.cid,
    #
    col.add.TE, col.add.ci, col.add.cluster, col.add.cor,
    col.add.cycles, col.add.effect, col.add.effect.ci,
    col.add.event.c, col.add.event.e, col.add.event.n.c,
    col.add.event.n.e, col.add.event.time.c, col.add.event.time.e,
    col.add.event.time.n.c, col.add.event.time.n.e,
    col.add.mean.c, col.add.mean.e,
    col.add.mean.sd.n.c, col.add.mean.sd.n.e, col.add.n.c,
    col.add.n.e, col.add.sd.c, col.add.sd.e, col.add.seTE,
    col.add.studlab, col.add.time.c, col.add.time.e,
    col.add.w.common, col.add.w.random,
    #
    ref, TE.common, TE.random,
    overall, common, random, prediction,
    #
    k.all, n.pooled,
    #
    ymin.common, ymin.random, ymin.ref, ymax, ymax.ref,
    #
    header.line, header.line.pos, col.header.line,
    #
    lwd, lty.common, lty.random, xlim,
    #
    cid.below.null, cid.above.null, lty.cid,
    fill.cid.below.null, fill.cid.above.null, fill,
    #
    main, rows.main, gap.main, just.main, xpos.main, fs.main, ff.main,
    col.main, lineheight.main,
    #
    grob.xlab, xlab.pos, xlab.ypos, fs.xlab, ff.xlab,
    #
    bottom.lr, grob.smlab,
    print.label, grob.label.left, grob.label.right,
    y.bottom.lr, fs.lr, ff.lr,
    #
    yS, axis.row, axis.label.row, axis, cap, fs.axis, ff.axis,
    #
    newline.TE, newline.ci, newline.cluster, newline.cor,
    newline.cycles, newline.effect,newline.effect.ci,
    newline.event.c, newline.event.e, newline.event.n.c,
    newline.event.n.e, newline.event.time.c, newline.event.time.e,
    newline.event.time.n.c, newline.event.time.n.e,
    newline.mean.c, newline.mean.e,
    newline.mean.sd.n.c, newline.mean.sd.n.e, newline.n.c,
    newline.n.e, newline.sd.c, newline.sd.e, newline.seTE,
    newline.studlab, newline.time.c, newline.time.e,
    newline.w.common, newline.w.random,
    #
    metabin, metacont, metacor, metagen, metainc, metamean,
    metaprop, metarate, metacum, metainf, metamerge,
    #
    addrow, addrows.below.overall,
    #
    colgap, colgap.left, colgap.right,
    colgap.studlab, colgap.forest, colgap.forest.left, colgap.forest.right,
    #
    studlab, TE.format, seTE.format, cluster.format, cycles.format,
    effect.format, ci.format, effect.ci.format) {
    
  if (new)
    grid.newpage()
  #
  layout <- forest_layout(
    nrow = nrow,
    widths = x1,
    spacing = spacing,
    rows.main = rows.main,
    spacing.main = spacing.main,
    bottom.rows = bottom.rows,
    bottom.heights = bottom.heights
  )
  #
  pushViewport(
    viewport(
      y = unit(0.5, "npc") +
        unit((bottom.depth.lines - top.depth.lines) / 2, "lines"),
      layout = layout))
  #
  if (rows.main > 0) {
    pushViewport(
      viewport(layout.pos.row = seq_len(rows.main),
               layout.pos.col = seq_len(length(x1))))
    #
    grid.text(main,
              x = unit(xpos.main, "npc"), y = unit(0.5, "npc"),
              just = just.main,
              gp = gpar(fontsize = fs.main, fontface = ff.main,
                        fontfamily = fontfamily, col = col.main,
                        lineheight = lineheight.main))
    #
    popViewport()
  }
  body.rows <- seq_len(axis.row)
  nrow.plot <- axis.row - if (rows.main > 0) rows.main + gap.main else 0
  #
  # Left side of forest plot
  #
  j <- 1
  #
  if (lsel) {
    #
    # Add text for label.e and label.c (if position was specified by the user)
    #
    if (!is.na(yHeadadd)) {
      if (!is.null(label.e.attach)) {
        vars.e <- paste0("col.", label.e.attach)
        if (all(vars.e %in% leftcols)) {
          id.e <- seq_along(leftcols)[leftcols %in% vars.e]
          id.e <- 2 * (range(id.e) - 1) + 1
          id.e <- seq(min(id.e), max(id.e))
          #
          add.text(col.label.e, id.e)
        }
      }
      #
      if (!is.null(label.c.attach)) {
        vars.c <- paste0("col.", label.c.attach)
        if (all(vars.c %in% leftcols)) {
          id.c <- seq_along(leftcols)[leftcols %in% vars.c]
          id.c <- 2 * (range(id.c) - 1) + 1
          id.c <- seq(min(id.c), max(id.c))
          #
          add.text(col.label.c, id.c)
        }
      }
    }
    #
    for (i in seq_along(leftcols)) {
      add.text(cols[[leftcols[i]]], j)
      #
      if (!is.na(yHeadadd)) {
        if (is.null(label.e.attach)) {
          if (metabin) {
            if (leftcols[i] == "col.n.e" & just.label.e == "right")
              add.text(col.label.e, j)
            else if (leftcols[i] == "col.event.e" &
                     just.label.e %in% c("left", "center"))
              add.text(col.label.e, j)
          }
          else if (metacont) {
            if (leftcols[i] == "col.sd.e" & just.label.e == "right")
              add.text(col.label.e, j)
            else if (leftcols[i] == "col.mean.e" &
                     just.label.e %in% c("left", "center"))
              add.text(col.label.e, j)
          }
          else if (metainc) {
            if (leftcols[i] == "col.time.e" & just.label.e == "right")
              add.text(col.label.e, j)
            else if (leftcols[i] == "col.event.e" &
                     just.label.e %in% c("left", "center"))
              add.text(col.label.e, j)
          }
          else if (metamean) {
            if (revman5 & leftcols[i] == "col.n.e" &
                just.label.e == "right")
              add.text(col.label.e, j)
            else if (!revman5 & leftcols[i] == "col.sd.e" &
                     just.label.e == "right")
              add.text(col.label.e, j)
            else if (leftcols[i] == "col.sd.e" &
                     just.label.e %in% c("left", "center"))
              add.text(col.label.e, j)
          } 
        }
        #
        if (is.null(label.c.attach)) {
          if (metabin) {
            if (leftcols[i] == "col.n.c" & just.label.c == "right")
              add.text(col.label.c, j)
            else if (leftcols[i] == "col.event.c" &
                     just.label.c %in% c("left", "center"))
              add.text(col.label.c, j)
          }
          else if (metacont) {
            if (leftcols[i] == "col.sd.c" & just.label.c == "right")
              add.text(col.label.c, j)
            else if (leftcols[i] == "col.mean.c" &
                     just.label.c %in% c("left", "center"))
              add.text(col.label.c, j)
          }
          else if (metainc) {
            if (leftcols[i] == "col.time.c" & just.label.c == "right")
              add.text(col.label.c, j)
            else if (leftcols[i] == "col.event.c" &
                     just.label.c %in% c("left", "center"))
              add.text(col.label.c, j)
          }
        }
        #
        if (newline.studlab & leftcols[i] == "col.studlab")
          add.text(col.add.studlab, j)
        if (newline.effect & leftcols[i] == "col.effect")
          add.text(col.add.effect, j)
        if (newline.ci & leftcols[i] == "col.ci")
          add.text(col.add.ci, j)
        if (newline.effect.ci & leftcols[i] == "col.effect.ci")
          add.text(col.add.effect.ci, j)
        if (newline.event.n.e & leftcols[i] == "col.event.n.e")
          add.text(col.add.event.n.e, j)
        if (newline.event.n.c & leftcols[i] == "col.event.n.c")
          add.text(col.add.event.n.c, j)
        if (newline.event.time.e & leftcols[i] == "col.event.time.e")
          add.text(col.add.event.time.e, j)
        if (newline.event.time.c & leftcols[i] == "col.event.time.c")
          add.text(col.add.event.time.c, j)
        if (newline.event.time.n.e & leftcols[i] == "col.event.time.n.e")
          add.text(col.add.event.time.n.e, j)
        if (newline.event.time.n.c & leftcols[i] == "col.event.time.n.c")
          add.text(col.add.event.time.n.c, j)
        if (newline.mean.sd.n.e & leftcols[i] == "col.mean.sd.n.e")
          add.text(col.add.mean.sd.n.e, j)
        if (newline.mean.sd.n.c & leftcols[i] == "col.mean.sd.n.c")
          add.text(col.add.mean.sd.n.c, j)
        if (newline.w.common & leftcols[i] == "col.w.common")
          add.text(col.add.w.common, j)
        if (newline.w.random & leftcols[i] == "col.w.random")
          add.text(col.add.w.random, j)
        if (newline.TE & leftcols[i] == "col.TE")
          add.text(col.add.TE, j)
        if (newline.seTE & leftcols[i] == "col.seTE")
          add.text(col.add.seTE, j)
        if (newline.cluster & leftcols[i] == "col.cluster")
          add.text(col.add.cluster, j)
        if (newline.cycles & leftcols[i] == "col.cycles")
          add.text(col.add.cycles, j)
        if (newline.n.e & leftcols[i] == "col.n.e")
          add.text(col.add.n.e, j)
        if (newline.n.c & leftcols[i] == "col.n.c")
          add.text(col.add.n.c, j)
        if (newline.event.e & leftcols[i] == "col.event.e")
          add.text(col.add.event.e, j)
        if (newline.event.c & leftcols[i] == "col.event.c")
          add.text(col.add.event.c, j)
        if (newline.mean.e & leftcols[i] == "col.mean.e")
          add.text(col.add.mean.e, j)
        if (newline.mean.c & leftcols[i] == "col.mean.c")
          add.text(col.add.mean.c, j)
        if (newline.sd.e & leftcols[i] == "col.sd.e")
          add.text(col.add.sd.e, j)
        if (newline.sd.c & leftcols[i] == "col.sd.c")
          add.text(col.add.sd.c, j)
        if (newline.cor & leftcols[i] == "col.cor")
          add.text(col.add.cor, j)
        if (newline.time.e & leftcols[i] == "col.time.e")
          add.text(col.add.time.e, j)
        if (newline.time.c & leftcols[i] == "col.time.c")
          add.text(col.add.time.c, j)
        #
        # Add text in first line of forest plot for new columns
        #
        if (newcols)
          if (length(leftcols.new) > 0 &
              leftcols[i] %in% paste0("col.", leftcols.new)) {
            sel <- paste0("col.", leftcols.new) == leftcols[i]
            #
            # Check for "\n" in label of new column
            #
            clines <- twolines(leftlabs.new[sel], leftcols[i])
            #
            just.new <- just.addcols.left[sel]
            #
            if (just.new == "left")
              xpos.new <- 0
            else if (just.new == "center")
              xpos.new <- 0.5
            else if (just.new == "right")
              xpos.new <- 1
            #
            # Add first line
            #
            if (clines$newline)
              add.text(tgl(clines$top, xpos.new, just.new, fs.head, ff.head,
                           fontfamily), j)
          }
      }
      #
      j <- j + 2
    }
  }
  #
  # Produce forest plot
  #
  draw.lines(col.forest, j, seq_len(axis.row),
             ref, TE.common, unique(TE.random),
             overall, common, random, prediction,
             ymin.common, ymin.random, ymin.ref,
             ymax + 0.5 * header.line * addrow,
             ymax.ref + 0.5 * header.line * addrow,
             lwd, lty.common, lty.random, col.common, col.random,
             xlim[1], xlim[2],
             cid.below.null, cid.above.null, lty.cid, col.cid,
             fill.cid.below.null, fill.cid.above.null,
             fill,
             col.lines)
  #
  if (axis$automatic && axis$draw.labels && length(axis$at) > 1) {
    # Resolve layout-relative widths and inherited font scaling on this device.
    pushViewport(viewport(layout.pos.row = axis.label.row, layout.pos.col = j,
                          xscale = col.forest$range))
    keep <- thin_axis_labels(
      axis$at, convertWidth(axis$widths, "mm", valueOnly = TRUE),
      convertWidth(unit(1, "npc"), "mm", valueOnly = TRUE), xlim)
    popViewport()
    axis$at <- axis$at[keep]
    axis$label <- axis$label[keep]
  }
  #
  # Length of the x-axis line
  #
  if (length(axis$at) > 0) {
    if (cap == "none")
      axis$range <- xlim
    else if (cap == "lower")
      axis$range <- c(min(axis$at), max(xlim))
    else if (cap == "upper")
      axis$range <- c(min(xlim), max(axis$at))
    else
      axis$range <- range(axis$at)
  }
  else
    axis$range <- numeric(0)
  #
  axis$widths <- NULL
  #
  draw.axis(col.forest, j, axis.row, axis.label.row, axis,
             fs.axis, ff.axis, fontfamily, lwd,
             col.lines, col.label)
  #
  if (bottom.lr)
    add.text(grob.smlab, j, xscale = col.forest$range)
  #
  if (print.label) {
    if (!bottom.lr) {
      if (!is.na(ref)) {
        add.text(grob.label.left, j, xscale = col.forest$range)
        add.text(grob.label.right, j, xscale = col.forest$range)
      }
    }
    else {
      add.text(grob.label.left, j, xscale = col.forest$range)
      add.text(grob.label.right, j, xscale = col.forest$range)
    }
  }
  #
  draw.forest(col.forest, j)
  #
  add.text(grob.xlab, j, xscale = col.forest$range)
  #
  j <- j + 2
  #
  #
  # Right side of forest plot
  #
  #
  if (rsel | RoB.available) {
    #
    # Add text for label.e and label.c (if position was specified by the user)
    #
    if (!is.na(yHeadadd)) {
      if (!is.null(label.e.attach)) {
        vars.e <- paste0("col.", label.e.attach)
        if (all(vars.e %in% rightcols)) {
          id.e <- seq_along(rightcols)[rightcols %in% vars.e]
          id.e <- 2 * (range(id.e) - 1)
          id.e <- seq(min(id.e), max(id.e))
          #
          add.text(col.label.e, j + id.e)
        }
      }
      #
      if (!is.null(label.c.attach)) {
        vars.c <- paste0("col.", label.c.attach)
        if (all(vars.c %in% rightcols)) {
          id.c <- seq_along(rightcols)[rightcols %in% vars.c]
          id.c <- 2 * (range(id.c) - 1)
          id.c <- seq(min(id.c), max(id.c))
          #
          add.text(col.label.c, j + id.c)
        }
      }
    }
    #
    i.rob <- 0
    #
    for (i in seq_along(rightcols)) {
      if (substring(rightcols[i], 1, 8) == "col.RoB.") {
        i.rob <- i.rob + 1
        #
        add.rob(cols[[rightcols[i]]], j, 0.85, fs.rob.symbols, ff.rob.symbols,
                fontfamily,
                rob[[rightcols[[i]]]],
                rob.categories[[i.rob]], rob.symbols[[i.rob]], rob.col[[i.rob]])
      }
      else
        add.text(cols[[rightcols[i]]], j)
      #
      if (!is.na(yHeadadd)) {
        if (is.null(label.e.attach)) {
          if (metabin) {
            if (rightcols[i] == "col.n.e" & just.label.e == "right")
              add.text(col.label.e, j)
            else if (rightcols[i] == "col.event.e" &
                     just.label.e %in% c("left", "center"))
              add.text(col.label.e, j)
          }
          else if (metacont) {
            if (rightcols[i] == "col.sd.e" & just.label.e == "right")
              add.text(col.label.e, j)
            else if (rightcols[i] == "col.mean.e" &
                     just.label.e %in% c("left", "center"))
              add.text(col.label.e, j)
          }
          else if (metainc) {
            if (rightcols[i] == "col.time.e" & just.label.e == "right")
              add.text(col.label.e, j)
            else if (rightcols[i] == "col.event.e" &
                     just.label.e %in% c("left", "center"))
              add.text(col.label.e, j)
          }
          else if (metamean) {
            if (revman5 & rightcols[i] == "col.n.e" & just.label.e == "right")
              add.text(col.label.e, j)
            else if (!revman5 & rightcols[i] == "col.sd.e" &
                     just.label.e == "right")
              add.text(col.label.e, j)
            else if (rightcols[i] == "col.sd.e" &
                     just.label.e %in% c("left", "center"))
              add.text(col.label.e, j)
          }
        }
        #
        if (is.null(label.c.attach)) {
          if (metabin) {
            if (rightcols[i] == "col.n.c" & just.label.c == "right")
              add.text(col.label.c, j)
            else if (rightcols[i] == "col.event.c" &
                     just.label.c %in% c("left", "center"))
              add.text(col.label.c, j)
          }
          else if (metacont) {
            if (rightcols[i] == "col.sd.c" & just.label.c == "right")
              add.text(col.label.c, j)
            else if (rightcols[i] == "col.mean.c" &
                     just.label.c %in% c("left", "center"))
              add.text(col.label.c, j)
          }
          else if (metainc) {
            if (rightcols[i] == "col.time.c" & just.label.c == "right")
              add.text(col.label.c, j)
            else if (rightcols[i] == "col.event.c" &
                     just.label.c %in% c("left", "center"))
              add.text(col.label.c, j)
          }
        }
        #
        if (!is.null(rob.attach)) {
          if (rightcols[i] == rob.attach) {
            id.rob <- seq_along(rightcols)[rightcols %in% colnames(rob)]
            id.rob <- 2 * (range(id.rob) - min(id.rob))
            id.rob <- seq(min(id.rob), max(id.rob))
            add.text(col.rob, j + id.rob)
          }
        }
        #
        if (newline.studlab & rightcols[i] == "col.studlab")
          add.text(col.add.studlab, j)
        if (newline.effect & rightcols[i] == "col.effect")
          add.text(col.add.effect, j)
        if (newline.ci & rightcols[i] == "col.ci")
          add.text(col.add.ci, j)
        if (newline.effect.ci & rightcols[i] == "col.effect.ci")
          add.text(col.add.effect.ci, j)
        if (newline.mean.sd.n.e & rightcols[i] == "col.mean.sd.n.e")
          add.text(col.add.mean.sd.n.e, j)
        if (newline.mean.sd.n.c & rightcols[i] == "col.mean.sd.n.c")
          add.text(col.add.mean.sd.n.c, j)
        if (newline.w.common & rightcols[i] == "col.w.common")
          add.text(col.add.w.common, j)
        if (newline.w.random & rightcols[i] == "col.w.random")
          add.text(col.add.w.random, j)
        if (newline.TE & rightcols[i] == "col.TE")
          add.text(col.add.TE, j)
        if (newline.seTE & rightcols[i] == "col.seTE")
          add.text(col.add.seTE, j)
        if (newline.cluster & rightcols[i] == "col.cluster")
          add.text(col.add.cluster, j)
        if (newline.cycles & rightcols[i] == "col.cycles")
          add.text(col.add.cycles, j)
        if (newline.n.e & rightcols[i] == "col.n.e")
          add.text(col.add.n.e, j)
        if (newline.n.c & rightcols[i] == "col.n.c")
          add.text(col.add.n.c, j)
        if (newline.event.e & rightcols[i] == "col.event.e")
          add.text(col.add.event.e, j)
        if (newline.event.c & rightcols[i] == "col.event.c")
          add.text(col.add.event.c, j)
        if (newline.event.time.e & rightcols[i] == "col.event.time.e")
          add.text(col.add.event.time.e, j)
        if (newline.event.time.c & rightcols[i] == "col.event.time.c")
          add.text(col.add.event.time.c, j)
        if (newline.event.time.n.e & rightcols[i] == "col.event.time.n.e")
          add.text(col.add.event.time.n.e, j)
        if (newline.event.time.n.c & rightcols[i] == "col.event.time.n.c")
          add.text(col.add.event.time.n.c, j)
        if (newline.mean.e & rightcols[i] == "col.mean.e")
          add.text(col.add.mean.e, j)
        if (newline.mean.c & rightcols[i] == "col.mean.c")
          add.text(col.add.mean.c, j)
        if (newline.sd.e & rightcols[i] == "col.sd.e")
          add.text(col.add.sd.e, j)
        if (newline.sd.c & rightcols[i] == "col.sd.c")
          add.text(col.add.sd.c, j)
        if (newline.cor & rightcols[i] == "col.cor")
          add.text(col.add.cor, j)
        if (newline.time.e & rightcols[i] == "col.time.e")
          add.text(col.add.time.e, j)
        if (newline.time.c & rightcols[i] == "col.time.c")
          add.text(col.add.time.c, j)
        #
        # Add text in first line of forest plot for new columns
        #
        if (newcols)
          if (length(rightcols.new) > 0 &
              rightcols[i] %in% paste0("col.", rightcols.new)) {
            sel <- paste0("col.", rightcols.new) == rightcols[i]
            #
            # Check for "\n" in label of new column
            #
            clines <- twolines(rightlabs.new[sel], rightcols[i])
            #
            just.new <- just.addcols.right[sel]
            #
            if (just.new == "left")
              xpos.new <- 0
            else if (just.new == "center")
              xpos.new <- 0.5
            else if (just.new == "right")
              xpos.new <- 1
            #
            # Add first line
            #
            if (clines$newline)
              add.text(tgl(clines$top, xpos.new, just.new,
                           fs.head, ff.head, fontfamily), j)
          }
      }
      #
      j <- j + 2
    }
  }
  #
  # Add header line
  #
  if (jama)
    hcols <- lsel * (2 * length(leftcols) - 1)
  else
    hcols <- lsel * 2 * length(leftcols) + 1 + rsel * 2 * length(rightcols)
  #
  if (ev.n.bin) {
    sel1 <- grep("col.event.n.e",
                 c(leftcols, if (all(rightcols != "col.")) rightcols))
    sel2 <- grep("col.event.n.c",
                 c(leftcols, if (all(rightcols != "col.")) rightcols))
    #
    if (length(sel1) > 0 & length(sel2) > 0) {
      if (sel1 > sel2) {
        sel3 <- sel2
        sel2 <- sel1
        sel1 <- sel2
      }
      #
      for (i in seq(2 * sel1 - 1, 2 * sel2 - 1)) {
        pushViewport(
          viewport(
            layout.pos.row = body.rows,
            layout.pos.col = i,
            xscale = col.forest$range))
        #
        grid.lines(x = unit(0:1, "npc"),
                   y = unit(nrow.plot - 1.5 + 0.5 * addrow, "lines"),
                   gp = gpar(lwd = lwd))
        #
        popViewport()
      }
    }
  }
  #
  if (m.s.n.cont) {
    sel1 <- grep("col.mean.sd.n.e",
                 c(leftcols, if (all(rightcols != "col.")) rightcols))
    sel2 <- grep("col.mean.sd.n.c",
                 c(leftcols, if (all(rightcols != "col.")) rightcols))
    #
    if (length(sel1) > 0 & length(sel2) > 0) {
      if (sel1 > sel2) {
        sel3 <- sel2
        sel2 <- sel1
        sel1 <- sel2
      }
      #
      for (i in seq(2 * sel1 - 1, 2 * sel2 - 1)) {
        pushViewport(
          viewport(
            layout.pos.row = body.rows,
            layout.pos.col = i,
            xscale = col.forest$range))
        #
        grid.lines(x = unit(0:1, "npc"),
                   y = unit(nrow.plot - 1.5 + 0.5 * addrow, "lines"),
                   gp = gpar(lwd = lwd))
        #
        popViewport()
      }
    }
  }
  #
  if (ev.t.inc) {
    cols.all <- c(leftcols, if (all(rightcols != "col.")) rightcols)
    sel1 <- grep("col.event.time.e|col.event.time.n.e", cols.all)
    sel2 <- grep("col.event.time.c|col.event.time.n.c", cols.all)
    #
    if (length(sel1) > 0 & length(sel2) > 0) {
      if (sel1 > sel2) {
        sel3 <- sel2
        sel2 <- sel1
        sel1 <- sel3
      }
      #
      for (i in seq(2 * sel1 - 1, 2 * sel2 - 1)) {
        pushViewport(
          viewport(
            layout.pos.row = body.rows,
            layout.pos.col = i,
            xscale = col.forest$range))
        #
        grid.lines(x = unit(0:1, "npc"),
                   y = unit(nrow.plot - 1.5 + 0.5 * addrow, "lines"),
                   gp = gpar(lwd = lwd))
        #
        popViewport()
      }
    }
  }
  #
  if (header.line) {
    if (header.line.pos == "both") {
      for (i in seq_len(hcols)) {
        pushViewport(
          viewport(
            layout.pos.row = body.rows,
            layout.pos.col = i,
            xscale = col.forest$range))
        #
        grid.lines(x = unit(0:1, "npc"),
                   y = unit(nrow.plot + 0.5 * addrow, "lines"),
                   gp = gpar(lwd = lwd, col = col.header.line))
        #
        popViewport()
      }
    }
    #
    for (i in seq_len(hcols)) {
      pushViewport(
        viewport(
          layout.pos.row = body.rows,
          layout.pos.col = i,
          xscale = col.forest$range))
      #
      grid.lines(x = unit(0:1, "npc"),
                 y = unit(ymax + 0.5 * addrow, "lines"),
                 gp = gpar(lwd = lwd, col = col.header.line))
      #
      popViewport()
    }
  }
  #
  # Add JAMA lines
  #
  if (jama & header.line & !by) {
    for (i in seq_len(hcols)) {
      pushViewport(
        viewport(
          layout.pos.row = body.rows,
          layout.pos.col = i,
          xscale = col.forest$range))
      #
      for (j in seq_len(k.all + n.pooled))
        grid.lines(x = unit(0:1, "npc"),
                   y = unit(ymax + 0.5 * addrow - j, "lines"),
                   gp = gpar(lwd = 0.5 * lwd, col = col.jama.line))
      #
      popViewport()
    }
  }
  #
  popViewport()
  
  
  res <- list(xlim = xlim, addrows.below.overall = addrows.below.overall,
              #
              colgap = colgap,
              colgap.left = colgap.left,
              colgap.right = colgap.right,
              colgap.studlab = colgap.studlab,
              colgap.forest = colgap.forest,
              colgap.forest.left = colgap.forest.left,
              colgap.forest.right = colgap.forest.right,
              #
              main = main,
              gap.main = gap.main,
              just.main = just.main,
              xpos.main = xpos.main,
              fs.main = fs.main,
              ff.main = ff.main,
              col.main = col.main,
              lineheight.main = lineheight.main,
              #
              studlab = studlab,
              TE.format = TE.format,
              seTE.format = seTE.format,
              cluster.format = cluster.format,
              cycles.format = cycles.format,
              effect.format = effect.format,
              ci.format = ci.format,
              effect.ci.format = effect.ci.format)
  #
  if (ev.n.bin | ev.n.prop)
    res$effect.ci.format <- effect.ci.format
  #
  if (ev.n.bin)
    res$effect.ci.format <- effect.ci.format
  #
  if (length(cols.new) > 0) {
    for (i in names(cols.new))
      res[[i]] <- cols.new[[i]]
  }
  #
  res$leftcols <- leftcols
  res$leftlabs <- leftlabs
  res$rightcols <- rightcols
  res$rightlabs <- rightlabs
  #
  invisible(res)
}
