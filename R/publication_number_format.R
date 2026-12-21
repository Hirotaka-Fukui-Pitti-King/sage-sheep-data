# Presentation only: never apply to stored or estimated numeric data.
publication_number <- function(x, scientific=c("unicode","latex","text")) {
  scientific <- match.arg(scientific)
  stopifnot(is.numeric(x))
  out <- rep(NA_character_,length(x))
  finite <- is.finite(x)
  small <- finite & x!=0 & abs(x)<0.001
  ordinary <- finite & !small
  out[ordinary] <- formatC(ifelse(x[ordinary]==0,0,x[ordinary]),format="f",
                            digits=3,decimal.mark=".")
  if(any(small)) {
    raw <- formatC(x[small],format="e",digits=3,decimal.mark=".")
    mantissa <- sub("e.*$","",raw)
    exponent <- as.integer(sub("^.*e","",raw))
    if(scientific=="unicode") {
      # chartr treats '-' inside its alphabet as a range operator.
      # Explicit Unicode escapes also keep this source ASCII on Windows.
      alphabet <- strsplit("+-0123456789","",fixed=TRUE)[[1L]]
      symbols <- intToUtf8(c(0x207A,0x207B,0x2070,0x00B9,0x00B2,0x00B3,
                             0x2074,0x2075,0x2076,0x2077,0x2078,0x2079),
                           multiple=TRUE)
      map <- setNames(symbols,alphabet)
      superscript <- vapply(strsplit(as.character(exponent),"",fixed=TRUE),
        function(z) paste0(unname(map[z]),collapse=""),character(1),USE.NAMES=FALSE)
      out[small] <- paste0(mantissa," \u00d7 10",superscript)
    } else if(scientific=="latex") {
      out[small] <- paste0(mantissa,"\\times 10^{",exponent,"}")
    } else out[small] <- raw
  }
  out[is.infinite(x)] <- as.character(x[is.infinite(x)])
  out
}
publication_axis <- function(x) publication_number(x,"unicode")
publication_integer_breaks <- function(x) {
  x <- x[is.finite(x)]
  if(!length(x)) return(numeric())
  b <- pretty(x)
  b[b==trunc(b)]
}
publication_integer_labels <- function(x) formatC(x,format="f",digits=0,decimal.mark=".")

# Explicitly select the numeric estimate columns; counts/years remain unchanged.
publication_table <- function(x,columns,scientific="unicode") {
  stopifnot(is.data.frame(x),all(columns %in% names(x)))
  for(k in columns) x[[k]] <- publication_number(x[[k]],scientific)
  x
}

check_publication_number <- function() {
  stopifnot(identical(publication_number(c(34.642022,0,-0.000123456,2.664535e-15),"text"),
     c("34.642","0.000","-1.235e-04","2.665e-15")),
    identical(publication_number(c(1e-4,-1e-8,2.664535e-15),"unicode"),
      c("1.000 \u00d7 10\u207b\u2074","-1.000 \u00d7 10\u207b\u2078",
        "2.665 \u00d7 10\u207b\u00b9\u2075")),
    identical(publication_number(c(0.001,0,NA_real_,-0.000123456),"latex"),
      c("0.001","0.000",NA_character_,"-1.235\\times 10^{-4}")),
    is.na(publication_number(NA_real_)),
    identical(publication_table(data.frame(year=2024L,value=.123456),"value")$year,2024L))
  invisible(TRUE)
}


# Opaque equivalents of colors composited individually over white.
# Plot lines are drawn after the ribbons, preserving all mean/median curves.
publication_ribbon_colors <- function(colors, opacity) {
  stopifnot(opacity > 0, opacity < 1)
  x <- grDevices::col2rgb(colors)
  x <- round(opacity * x + (1-opacity) * 255)
  stats::setNames(grDevices::rgb(x[1,], x[2,], x[3,], maxColorValue=255),
                 names(colors))
}

# Number facet_wrap panels in display order; keep the existing labels.
publication_panel_labeller <- function(base = ggplot2::label_value,
                                       parsed = FALSE) {
  force(base)
  force(parsed)
  f <- function(labels) {
    if (nrow(labels) <= 1L) return(if (parsed) ggplot2::label_parsed(labels) else base(labels))
    stopifnot(nrow(labels) <= length(letters))
    tags <- paste0("(", letters[seq_len(nrow(labels))], ")")
    if (parsed) {
      labels[[1L]] <- paste0(encodeString(tags, quote='"'), "~", labels[[1L]])
      return(ggplot2::label_parsed(labels))
    }
    out <- base(labels)
    out[[1L]] <- paste(tags, out[[1L]])
    out
  }
  structure(f, class="labeller")
}


# Position selected country codes in whitespace, away from all vertical
# intervals and previously placed labels. Coordinates are normalized to
# the shared (not facet-specific) data ranges. Conservative text boxes
# approximate the space occupied by three-letter ISO codes at 2.5 mm.
# The displayed points and intervals retain their exact original values.
publication_interval_labels <- function(d, x, countries, xpad=.20, ypad=.15) {
  stopifnot(all(c(x,"median","q05","q95","iso3c","spec") %in% names(d)),
            all(is.finite(as.matrix(d[c(x,"median","q05","q95")]))),
            !anyDuplicated(d[c("spec","iso3c")]))
  xr <- range(d[[x]])
  yr <- range(c(d$q05,d$q95))
  dx <- diff(xr)
  dy <- diff(yr)
  stopifnot(dx>0,dy>0)
  z <- d
  z$nx <- (z[[x]]-xr[1])/dx
  z$ny <- (z$median-yr[1])/dy
  z$lo <- (z$q05-yr[1])/dy
  z$hi <- (z$q95-yr[1])/dy
  # Label centers, with room for text at the outer plot boundaries.
  grid <- expand.grid(cx=seq(-xpad+.065,1+xpad-.065,by=.025),
                      cy=seq(-ypad+.04,1+ypad-.04,by=.025))
  halfw <- .060
  halfh <- .037
  margin <- .012
  out <- lapply(split(z,z$spec),function(g) {
    stopifnot(all(countries %in% g$iso3c))
    selected <- g[match(countries,g$iso3c),,drop=FALSE]
    selected$label_x <- NA_real_
    selected$label_y <- NA_real_
    selected$segment_x <- NA_real_
    selected$segment_y <- NA_real_
    placed <- matrix(numeric(),nrow=0,ncol=2)
    # Reject any label box intersecting any country's vertical interval,
    # including the endpoints and the median marker.
    for(i in seq_len(nrow(selected))) {
      p <- selected[i,]
      valid <- rep(TRUE,nrow(grid))
      for(j in seq_len(nrow(g))) {
        valid <- valid & !(abs(grid$cx-g$nx[j]) <= halfw+margin &
          grid$cy+halfh+margin >= min(g$lo[j],g$ny[j]) &
          grid$cy-halfh-margin <= max(g$hi[j],g$ny[j]))
      }
      if(nrow(placed)) for(j in seq_len(nrow(placed))) {
        valid <- valid & !(abs(grid$cx-placed[j,1]) <= 2*halfw+margin &
                          abs(grid$cy-placed[j,2]) <= 2*halfh+margin)
      }
      if(!any(valid)) stop("No clear label position for ",p$iso3c," in ",p$spec)
      # Prefer the nearest blank space to the actual median. The text
      # has a short, neutral leader only when displaced from the marker.
      cost <- (grid$cx-p$nx)^2+(grid$cy-p$ny)^2
      cost[!valid] <- Inf
      k <- which.min(cost)
      cx <- grid$cx[k]; cy <- grid$cy[k]
      placed <- rbind(placed,c(cx,cy))
      # Stop the leader at the text box edge, rather than under its text.
      vx <- p$nx-cx; vy <- p$ny-cy
      f <- min(if(abs(vx)>0) halfw/abs(vx) else Inf,
               if(abs(vy)>0) halfh/abs(vy) else Inf)
      f <- min(1,f)
      selected$label_x[i] <- xr[1]+dx*cx
      selected$label_y[i] <- yr[1]+dy*cy
      selected$segment_x[i] <- xr[1]+dx*(cx+f*vx)
      selected$segment_y[i] <- yr[1]+dy*(cy+f*vy)
    }
    selected
  })
  ans <- do.call(rbind,out)
  stopifnot(nrow(ans)==length(unique(d$spec))*length(countries),
            all(is.finite(as.matrix(ans[c("label_x","label_y","segment_x","segment_y")]))))
  ans
}
