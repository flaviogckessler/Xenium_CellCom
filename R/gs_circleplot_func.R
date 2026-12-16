library("RGraphSpaceExperiment")
library("SpatialExperiment")
library("patchwork")
library("CCPlotR")
##############################################################
# Set original directory
orig_dir <- getwd()
##############################################################
# Load objects
load("data/HD_CCC/gse_roi1_SPP1_edges.RData")
gse <- gs_save
rm(gs_save)

gse
##############################################################
# Set a reusable theme
my_theme <- theme_gspace_coords(theme = "th3", is_norm = TRUE, 
                                xlab = "Tissue coordinates 1", ylab = "Tissue coordinates 2")

# Set cell type colors
types <- c("Tumor", "Endothelial", "Fibroblast", "Myeloid", 
           "B cells", "T cells", "Intestinal Epithelial", "Smooth Muscle",
           "Neuronal", "Unassigned")
ct_pal <- c(palette.colors(9, "Paired"), "grey")
ct_pal <- setNames(ct_pal, types)
##############################################################
# Signals between cell types
# Number of connections between cell types: senders (rows) to receivers (columns)
pathway <- "SPP1"
links <- table(gs_edges(gse)[, c("sender_type", "receiver_type")])

p <- ggplot(as.data.frame(links), 
            aes(receiver_type, sender_type, fill = Freq)) +
  geom_tile(colour = "white") +
  geom_text(aes(label = Freq), size = 3, colour = "white") +
  scale_fill_viridis_c(option = "H", end = 0.75, name = "Connections") +
  labs(title = paste(pathway, "signaling between cell types"),
       x = "Receiver cell type", y = "Sender cell type") +
  coord_fixed() + theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

p
##############################################################
# Interactions between cell types
# LR pairs used by COMMOT
lr <- metadata(gse)$commot$lr_pairs

# Cell-type membership: one row per cell type, one column per cell,
# with 1 where the cell belongs to the type
membership <- Matrix::fac2sparse(droplevels(gse$celltype))

# Total signal from each cell type to each other, one LR pair at a time
df <- NULL
for (k in seq_len(nrow(lr))) {
  #--- Cell-to-cell signals of the LR pair
  lr_name <- paste(lr$ligand[k], lr$receptor[k], sep = "-")
  P_lr <- colPair(gse, lr_name, asSparse = TRUE)
  #--- Summed over the cells of each type: senders (rows) x receivers (columns)
  S <- as.matrix(membership %*% P_lr %*% Matrix::t(membership))
  #--- One row per pair of cell types
  df <- rbind(df, data.frame(source = rownames(S)[row(S)], 
                             target = colnames(S)[col(S)], score = as.vector(S), 
                             ligand = lr$ligand[k], receptor = lr$receptor[k]))
}
rm(lr_name,P_lr,S,membership)
# Top 5% of interactions
df_top <- df[df$score > quantile(df$score, 0.95), ]

# Circos plot of cell-cell interactions
p1<-cc_circos(df_top, cell_cols = ct_pal)
p1
##############################################################
##############################################################
# Creating GraphSpace toy for circle plot
##############################################################
##############################################################
#table(gse@colData$celltype_detailed)
celltype_freq <- table(gse@colData$celltype)
#sum(table(gse@colData$celltype))
celltype_freq <- as.data.frame(celltype_freq)

##############################################################
library(igraph)
g <- make_ring(length(celltype_freq$Var1), directed = TRUE)
V(g)$name <- as.vector(celltype_freq$Var1)
V(g)$freq <- celltype_freq$Freq
V(g)$nodeColor <- ct_pal[V(g)$name]
plot(g)

gs_toy <- GraphSpace(g, layout = layout_in_circle(g), simplify = FALSE)
gs_toy <- normalizeGraphSpace(gs_toy)

gs_toy

ggplot(gs_toy) +
  geom_edgespace() +
  geom_nodespace(aes(label = nodeLabel), label_size = 3,size=15) +
  theme_gspace_coords(is_norm = TRUE)

df_edges <- df_top |> dplyr::select(-c(ligand,receptor))
#df_edges <- df |> dplyr::select(-c(ligand,receptor))
colnames(df_edges) <- c("from","to","weight")

df_edges <- df_edges %>%
  dplyr::group_by(from, to) %>%
  dplyr::summarise(weight = sum(weight, na.rm = TRUE), .groups = "drop") |>
  dplyr::filter(weight > 0)

gs_toy <- gs_set_edges(gs_toy,df_edges)
#gs_edge_attr(gs_toy,"edgecolor") <- ct_pal[gs_edges(gs_toy)$name1]

ggplot(gs_toy) +
  geom_edgespace(aes(colour = name1,linewidth=weight),curve = 0,arrow_offset = 0) +
  geom_nodespace(aes(label = name,size = freq,fill = name), label_size = 3) +
  scale_size_continuous(range = c(5, 15),name = "Number of cells") +
  scale_linewidth_continuous(range = c(0.3, 2.5),name = "Pathway score") +
  scale_fill_manual(values = ct_pal, name = "Cell type") +
  scale_colour_manual(values = ct_pal, guide= "none") +
  theme_gspace_coords(is_norm = TRUE)

p2<-ggplot(gs_toy) +
  geom_edgespace(aes(colour = name1,linewidth=log(weight)),curve = 0) +
  geom_nodespace(aes(label = name,size = freq,fill = name), label_size = 3) +
  scale_size_continuous(range = c(5, 15),name = "log(Number of cells)") +
  scale_linewidth_continuous(range = c(0.3, 2.5),name = "Pathway score") +
  scale_fill_manual(values = ct_pal, name = "Cell type") +
  scale_colour_manual(values = ct_pal, guide= "none") +
  theme_gspace_coords(is_norm = TRUE)

##############################################################
# Circle layout optimization
library(igraph)
library(RGraphSpace)

optimize_circular_layout <- function(
    gs,
    tolerance = 0.08,
    node_penalty = NULL,
    edge_penalty = 1,
    n_restarts = 30,
    radius = 0.4,
    start_angle = 3 * pi / 4,
    clockwise = FALSE,
    seed = 123
) {
  
  set.seed(seed)
  
  # --------------------------------------------------
  # 1. Extract graph information
  # --------------------------------------------------
  
  g <- gs_graph(gs)
  
  n <- vcount(g)
  node_names <- V(g)$name
  
  stopifnot(
    n >= 3,
    tolerance >= 0,
    radius > 0,
    radius <= 0.5,
    edge_penalty > 0
  )
  
  edges <- as_edgelist(g, names = FALSE)
  
  # Exclude self-loops from collision calculations
  edges <- edges[edges[, 1] != edges[, 2], , drop = FALSE]
  
  m <- nrow(edges)
  
  # --------------------------------------------------
  # 2. Generate fixed circular positions
  # --------------------------------------------------
  
  direction <- if (clockwise) -1 else 1
  
  angles <- start_angle +
    direction * 2 * pi * (seq_len(n) - 1) / n
  
  positions <- cbind(
    x = 0.5 + radius * cos(angles),
    y = 0.5 + radius * sin(angles)
  )
  
  # --------------------------------------------------
  # 3. Identify eligible edge-node comparisons
  # --------------------------------------------------
  
  en <- expand.grid(
    edge = seq_len(m),
    node = seq_len(n)
  )
  
  # Exclude the source and target of each edge
  en <- en[
    en$node != edges[en$edge, 1] &
      en$node != edges[en$edge, 2],
    ,
    drop = FALSE
  ]
  
  # --------------------------------------------------
  # 4. Identify eligible edge-edge comparisons
  # --------------------------------------------------
  
  ee <- if (m >= 2) {
    t(combn(seq_len(m), 2))
  } else {
    matrix(integer(0), ncol = 2)
  }
  
  e1 <- ee[, 1]
  e2 <- ee[, 2]
  
  # Exclude pairs sharing any endpoint
  keep <- edges[e1, 1] != edges[e2, 1] &
    edges[e1, 1] != edges[e2, 2] &
    edges[e1, 2] != edges[e2, 1] &
    edges[e1, 2] != edges[e2, 2]
  
  ee <- ee[keep, , drop = FALSE]
  
  # Strict priority for edge-node collisions
  if (is.null(node_penalty)) {
    node_penalty <- nrow(ee) * edge_penalty + 1
  }
  
  # --------------------------------------------------
  # 5. Define the collision cost function
  # --------------------------------------------------
  
  evaluate_layout <- function(node_order) {
    
    # Map each node to its circular position
    pos <- order(node_order)
    
    from <- pos[edges[, 1]]
    to   <- pos[edges[, 2]]
    
    # ---- Edge-node collisions ----
    
    n_en <- 0
    
    if (nrow(en) > 0) {
      
      A <- positions[from[en$edge], , drop = FALSE]
      B <- positions[to[en$edge], , drop = FALSE]
      P <- positions[pos[en$node], , drop = FALSE]
      
      AB <- B - A
      AP <- P - A
      
      # Project P onto segment AB
      t <- rowSums(AP * AB) / rowSums(AB^2)
      
      # Restrict projection to the segment
      t <- pmax(0, pmin(1, t))
      
      closest <- A + AB * t
      
      distances <- sqrt(
        rowSums((P - closest)^2)
      )
      
      n_en <- sum(distances <= tolerance)
    }
    
    # ---- Edge-edge crossings ----
    
    n_ee <- 0
    
    if (nrow(ee) > 0) {
      
      i <- ee[, 1]
      j <- ee[, 2]
      
      lower <- pmin(from[i], to[i])
      upper <- pmax(from[i], to[i])
      
      inside1 <- from[j] > lower & from[j] < upper
      inside2 <- to[j]   > lower & to[j]   < upper
      
      # Chords cross when their endpoints alternate
      n_ee <- sum(xor(inside1, inside2))
    }
    
    c(
      edge_node = n_en,
      edge_edge = n_ee,
      cost = node_penalty * n_en +
        edge_penalty * n_ee
    )
  }
  
  # --------------------------------------------------
  # 6. Define initial node order
  # --------------------------------------------------
  
  node_degree <- degree(
    g,
    mode = "all",
    loops = FALSE
  )
  
  initial_order <- order(
    node_degree,
    decreasing = TRUE
  )
  
  # Keep the highest-degree node at the starting angle
  anchor <- initial_order[1]
  
  initial_score <- evaluate_layout(initial_order)
  
  best_order <- initial_order
  best_score <- initial_score
  
  # All possible swaps, excluding the anchor
  swaps <- combn(seq.int(2, n), 2)
  
  # --------------------------------------------------
  # 7. Multistart local search
  # --------------------------------------------------
  
  for (restart in seq_len(n_restarts + 1)) {
    
    current_order <- if (restart == 1) {
      
      initial_order
      
    } else {
      
      c(anchor, sample(setdiff(seq_len(n), anchor)))
      
    }
    
    current_score <- evaluate_layout(current_order)
    
    repeat {
      
      improved_order <- current_order
      improved_score <- current_score
      
      # Evaluate all possible pairwise node swaps
      for (j in seq_len(ncol(swaps))) {
        
        idx <- swaps[, j]
        
        candidate <- current_order
        
        candidate[idx] <- candidate[rev(idx)]
        
        candidate_score <- evaluate_layout(candidate)
        
        if (candidate_score["cost"] <
            improved_score["cost"]) {
          
          improved_order <- candidate
          improved_score <- candidate_score
        }
      }
      
      # Stop when no further improvement is possible
      if (improved_score["cost"] >=
          current_score["cost"]) {
        break
      }
      
      current_order <- improved_order
      current_score <- improved_score
    }
    
    # Retain the best solution across all restarts
    if (current_score["cost"] < best_score["cost"]) {
      
      best_order <- current_order
      best_score <- current_score
    }
    
    # Stop early if no collisions remain
    if (best_score["cost"] == 0) {
      break
    }
  }
  
  # --------------------------------------------------
  # 8. Generate optimized layout
  # --------------------------------------------------
  
  new_layout <- positions[order(best_order), , drop = FALSE]
  
  rownames(new_layout) <- node_names
  
  # --------------------------------------------------
  # 9. Return results
  # --------------------------------------------------
  
  list(
    layout = new_layout,
    node_order = node_names[best_order],
    initial_order = node_names[initial_order],
    initial_score = initial_score,
    optimized_score = best_score,
    node_penalty = node_penalty,
    edge_penalty = edge_penalty,
    tolerance = tolerance,
    comparison = rbind(
      Initial = initial_score,
      Optimized = best_score
    )
  )
}

result <- optimize_circular_layout(
  gs_toy,
  tolerance = 0.08,
  n_restarts = 50,
  clockwise = FALSE,
  seed = 123
)
result$node_order
result$comparison

gs_toy_optimized <- gs_toy
gs_coords(gs_toy_optimized) <- result$layout

p3<-ggplot(gs_toy_optimized) +
  geom_edgespace(aes(colour = name1,linewidth=log(weight)),curve = 0,) +
  geom_nodespace(aes(label = name,size = freq,fill = name), label_size = 3,label_fontface = "bold") +
  scale_size_continuous(range = c(5, 15),name = "log(Number of cells)") +
  scale_linewidth_continuous(range = c(0.3, 4),name = "Pathway score") +
  scale_fill_manual(values = ct_pal, name = "Cell type") +
  scale_colour_manual(values = ct_pal, guide= "none") +
  theme_gspace_coords(is_norm = TRUE)+
  labs(title = "Circle plot of \nSPP1 pathway cell-cell communication")
p3
p2 + p3
##############################################################
# Graph layout optimization (non-circle)
optimize_free_layout <- function(
    gs,
    tolerance = 0.08,
    min_dist = 0.14,
    node_penalty = NULL,
    edge_penalty = 1,
    length_penalty = 0.25,
    density_penalty = 0.25,
    isolate_penalty = 0.4,
    margin = 0.05,
    n_iter = 5000,
    n_restarts = 10,
    seed = 123
) {
  
  set.seed(seed)
  
  # --------------------------------------------------
  # 1. Extract nodes, edges and initial coordinates
  # --------------------------------------------------
  
  nodes <- RGraphSpace::gs_nodes(gs)
  edges <- RGraphSpace::gs_edges(gs)
  g <- RGraphSpace::gs_graph(gs)
  
  node_names <- as.character(nodes$name)
  n <- nrow(nodes)
  
  initial_layout <- as.matrix(nodes[, c("x", "y")])
  
  rownames(initial_layout) <- node_names
  
  stopifnot(
    n >= 2,
    all(is.finite(initial_layout)),
    !anyNA(node_names),
    !anyDuplicated(node_names),
    is.finite(tolerance),
    tolerance >= 0,
    min_dist > 0,
    margin >= 0,
    margin < 0.5,
    edge_penalty > 0,
    length_penalty >= 0,
    density_penalty >= 0,
    is.finite(isolate_penalty),
    isolate_penalty >= 0,
    n_iter >= 2,
    n_restarts >= 1
  )
  
  # Fit initial coordinates within canvas boundaries,
  # preserving the original aspect ratio
  
  if (any(initial_layout < margin) ||
      any(initial_layout > 1 - margin)) {
    
    layout_center <- (
      apply(initial_layout, 2, min) +
        apply(initial_layout, 2, max)
    ) / 2
    
    layout_span <- max(
      apply(initial_layout, 2, function(x) diff(range(x)))
    )
    
    if (layout_span == 0) {
      stop("Initial node coordinates are identical.")
    }
    
    initial_layout <- sweep(
      initial_layout, 2, layout_center, FUN = "-"
    )
    
    initial_layout <- initial_layout *
      (1 - 2 * margin) / layout_span + 0.5
  }
  
  # Convert edge endpoints to node indices
  
  E <- cbind(
    from = match(edges$name1, node_names),
    to   = match(edges$name2, node_names)
  )
  
  stopifnot(!anyNA(E))
  
  # Exclude self-loops from geometric calculations
  
  E <- E[E[, 1] != E[, 2], , drop = FALSE]
  
  m <- nrow(E)
  
  # --------------------------------------------------
  # 2. Identify isolated nodes and main component
  # --------------------------------------------------
  
  idx <- match(node_names, igraph::V(g)$name)
  
  stopifnot(!anyNA(idx))
  
  node_degree <- igraph::degree(
    g,
    mode = "all",
    loops = TRUE
  )[idx]
  
  # Nodes without incoming or outgoing edges
  
  isolated <- which(node_degree == 0)
  
  # Identify weakly connected components
  
  components_g <- igraph::components(
    g,
    mode = "weak"
  )
  
  membership <- components_g$membership[idx]
  
  main_component <- which.max(components_g$csize)
  
  # Nodes belonging to the principal component
  
  core <- which(
    membership == main_component &
      node_degree > 0
  )
  
  # --------------------------------------------------
  # 3. Precompute eligible comparisons
  # --------------------------------------------------
  
  pair_index <- function(k) {
    
    if (k < 2) {
      return(matrix(integer(0), ncol = 2))
    }
    
    t(combn(seq_len(k), 2))
  }
  
  # Node-node pairs
  
  nn <- pair_index(n)
  
  # Edge-node pairs
  
  en <- expand.grid(
    edge = seq_len(m),
    node = seq_len(n)
  )
  
  # Exclude source and target nodes
  
  en <- en[
    en$node != E[en$edge, 1] &
      en$node != E[en$edge, 2],
    ,
    drop = FALSE
  ]
  
  # Edge-edge pairs
  
  ee <- pair_index(m)
  
  i <- ee[, 1]
  j <- ee[, 2]
  
  # Exclude edges sharing endpoints
  
  keep <- E[i, 1] != E[j, 1] &
    E[i, 1] != E[j, 2] &
    E[i, 2] != E[j, 1] &
    E[i, 2] != E[j, 2]
  
  ee <- ee[keep, , drop = FALSE]
  
  # Automatically enforce absolute priority for
  # avoiding edge-node collisions
  
  if (is.null(node_penalty)) {
    
    node_penalty <-
      nrow(ee) * edge_penalty +
      length_penalty +
      density_penalty +
      isolate_penalty + 1
  }
  
  stopifnot(
    is.finite(node_penalty),
    node_penalty > edge_penalty
  )
  
  # --------------------------------------------------
  # 4. Auxiliary geometric functions
  # --------------------------------------------------
  
  # Euclidean distance between corresponding rows
  
  row_distance <- function(A, B) {
    
    sqrt(rowSums((A - B)^2))
  }
  
  # Distance between a point P and segment AB
  
  point_segment_distance <- function(P, A, B) {
    
    AB <- B - A
    AP <- P - A
    
    projection <- rowSums(AP * AB) /
      rowSums(AB^2)
    
    # Restrict projection to the segment
    
    projection <- pmax(0, pmin(1, projection))
    
    closest <- A + AB * projection
    
    row_distance(P, closest)
  }
  
  # Orientation of three points
  
  orientation <- function(A, B, C) {
    
    AB <- B - A
    AC <- C - A
    
    AB[, 1] * AC[, 2] -
      AB[, 2] * AC[, 1]
  }
  
  # Detect proper intersections between segments
  
  segment_intersection <- function(A, B, C, D) {
    
    o1 <- orientation(A, B, C)
    o2 <- orientation(A, B, D)
    o3 <- orientation(C, D, A)
    o4 <- orientation(C, D, B)
    
    (o1 * o2 < 0) & (o3 * o4 < 0)
  }
  
  # --------------------------------------------------
  # 5. Evaluate a candidate layout
  # --------------------------------------------------
  
  evaluate_layout <- function(layout) {
    
    # ----------------------------------------------
    # Node-node distances
    # ----------------------------------------------
    
    d_nn <- row_distance(
      layout[nn[, 1], , drop = FALSE],
      layout[nn[, 2], , drop = FALSE]
    )
    
    # Reject layouts with excessively close nodes
    
    if (any(d_nn < min_dist)) {
      
      return(c(
        edge_node = NA_real_,
        edge_edge = NA_real_,
        mean_edge_length = NA_real_,
        min_node_distance = min(d_nn),
        isolate_distance = NA_real_,
        cost = Inf
      ))
    }
    
    # ----------------------------------------------
    # Edge-node collisions
    # ----------------------------------------------
    
    n_en <- 0
    
    if (nrow(en) > 0) {
      
      A <- layout[E[en$edge, 1], , drop = FALSE]
      B <- layout[E[en$edge, 2], , drop = FALSE]
      P <- layout[en$node, , drop = FALSE]
      
      distances <- point_segment_distance(P, A, B)
      
      n_en <- sum(distances <= tolerance)
    }
    
    # ----------------------------------------------
    # Edge-edge intersections
    # ----------------------------------------------
    
    n_ee <- 0
    
    if (nrow(ee) > 0) {
      
      A <- layout[E[ee[, 1], 1], , drop = FALSE]
      B <- layout[E[ee[, 1], 2], , drop = FALSE]
      
      C <- layout[E[ee[, 2], 1], , drop = FALSE]
      D <- layout[E[ee[, 2], 2], , drop = FALSE]
      
      n_ee <- sum(segment_intersection(A, B, C, D))
    }
    
    # ----------------------------------------------
    # Edge-length penalty
    # ----------------------------------------------
    
    mean_length <- 0
    
    if (m > 0) {
      
      edge_lengths <- row_distance(
        layout[E[, 1], , drop = FALSE],
        layout[E[, 2], , drop = FALSE]
      )
      
      mean_length <- mean(edge_lengths)
    }
    
    # Normalize edge-length penalty
    
    p_length <- mean_length / sqrt(2)
    
    # ----------------------------------------------
    # Node-density penalty
    # ----------------------------------------------
    
    p_density <- mean(min_dist / d_nn)
    
    # ----------------------------------------------
    # Isolated-node proximity penalty
    # ----------------------------------------------
    
    p_isolate <- 0
    mean_isolate_distance <- 0
    
    if (length(isolated) > 0L &&
        length(core) > 0L) {
      
      # Pairwise distances between isolated and
      # principal-component nodes
      
      dx <- outer(
        layout[isolated, 1],
        layout[core, 1],
        FUN = "-"
      )
      
      dy <- outer(
        layout[isolated, 2],
        layout[core, 2],
        FUN = "-"
      )
      
      d_isolate <- sqrt(dx^2 + dy^2)
      
      # Distance to the nearest principal-component node
      
      nearest_core <- apply(d_isolate, 1, min)
      
      mean_isolate_distance <- mean(nearest_core)
      
      # Normalize isolated-node proximity penalty
      
      p_isolate <- mean_isolate_distance / sqrt(2)
    }
    
    # ----------------------------------------------
    # Final objective function
    # ----------------------------------------------
    
    cost <-
      node_penalty * n_en +
      edge_penalty * n_ee +
      length_penalty * p_length +
      density_penalty * p_density +
      isolate_penalty * p_isolate
    
    c(
      edge_node = n_en,
      edge_edge = n_ee,
      mean_edge_length = mean_length,
      min_node_distance = min(d_nn),
      isolate_distance = mean_isolate_distance,
      cost = cost
    )
  }
  
  # --------------------------------------------------
  # 6. Initialize optimization
  # --------------------------------------------------
  
  initial_score <- evaluate_layout(initial_layout)
  
  if (!is.finite(initial_score["cost"])) {
    
    stop(
      "Initial layout violates min_dist. ",
      "Reduce min_dist or provide a more dispersed layout."
    )
  }
  
  best_layout <- initial_layout
  best_score <- initial_score
  
  history <- numeric(n_restarts)
  
  # --------------------------------------------------
  # 7. Multistart simulated annealing
  # --------------------------------------------------
  
  for (restart in seq_len(n_restarts)) {
    
    if (restart == 1) {
      
      current_layout <- initial_layout
      
    } else if (restart %% 2 == 0) {
      
      current_layout <- best_layout
      
    } else {
      
      # Randomly reassign feasible initial positions
      
      current_layout <- initial_layout[
        sample.int(n), , drop = FALSE
      ]
    }
    
    rownames(current_layout) <- node_names
    
    current_score <- evaluate_layout(current_layout)
    
    # Retain improvements from restart initialization
    
    if (current_score["cost"] < best_score["cost"]) {
      
      best_layout <- current_layout
      best_score <- current_score
    }
    
    for (iter in seq_len(n_iter)) {
      
      progress <- (iter - 1) / (n_iter - 1)
      
      # --------------------------------------------
      # Annealing temperature
      # --------------------------------------------
      
      temp_start <- max(1, node_penalty / 4)
      temp_end <- 0.001
      
      temperature <- temp_start *
        (temp_end / temp_start)^progress
      
      # Progressively reduce displacement magnitude
      
      step_size <- 0.02 + 0.20 * (1 - progress)
      
      candidate <- current_layout
      
      # --------------------------------------------
      # Generate candidate layout
      # --------------------------------------------
      
      move <- runif(1)
      
      if (move < 0.10) {
        
        # Swap two nodes
        
        idx <- sample.int(n, 2)
        
        candidate[idx, ] <-
          candidate[rev(idx), ]
        
      } else if (move < 0.20) {
        
        # Relocate one node anywhere on the canvas
        
        idx <- sample.int(n, 1)
        
        candidate[idx, ] <- runif(
          2,
          min = margin,
          max = 1 - margin
        )
        
      } else {
        
        # Locally displace one node
        
        idx <- sample.int(n, 1)
        
        candidate[idx, ] <- candidate[idx, ] +
          rnorm(2, sd = step_size)
        
        # Enforce canvas boundaries
        
        candidate[idx, ] <- pmax(
          margin,
          pmin(1 - margin, candidate[idx, ])
        )
      }
      
      # --------------------------------------------
      # Evaluate candidate layout
      # --------------------------------------------
      
      candidate_score <- evaluate_layout(candidate)
      
      # Reject invalid layouts
      
      if (!is.finite(candidate_score["cost"])) {
        next
      }
      
      delta <- candidate_score["cost"] -
        current_score["cost"]
      
      # Accept better solutions and occasionally
      # worse solutions to escape local minima
      
      if (
        delta <= 0 ||
        runif(1) < exp(-delta / temperature)
      ) {
        
        current_layout <- candidate
        current_score <- candidate_score
      }
      
      # Store the best solution encountered
      
      if (current_score["cost"] < best_score["cost"]) {
        
        best_layout <- current_layout
        best_score <- current_score
      }
    }
    
    history[restart] <- best_score["cost"]
  }
  
  # --------------------------------------------------
  # 8. Return optimized layout and diagnostics
  # --------------------------------------------------
  
  rownames(best_layout) <- node_names
  colnames(best_layout) <- c("x", "y")
  
  list(
    layout = best_layout,
    initial_layout = initial_layout,
    
    initial_score = initial_score,
    optimized_score = best_score,
    
    comparison = rbind(
      Initial = initial_score,
      Optimized = best_score
    ),
    
    isolated_nodes = node_names[isolated],
    core_nodes = node_names[core],
    
    history = history,
    
    parameters = list(
      tolerance = tolerance,
      min_dist = min_dist,
      node_penalty = node_penalty,
      edge_penalty = edge_penalty,
      length_penalty = length_penalty,
      density_penalty = density_penalty,
      isolate_penalty = isolate_penalty,
      margin = margin,
      n_iter = n_iter,
      n_restarts = n_restarts,
      seed = seed
    )
  )
}

result <- optimize_free_layout(
  gs_toy,
  tolerance = 0.08,
  min_dist = 0.18,
  node_penalty = NULL,
  edge_penalty = 3,
  length_penalty = 0.25,
  density_penalty = 0.25,
  isolate_penalty = 2,
  margin = 0.08,
  n_iter = 5000,
  n_restarts = 10,
  seed = 123
)

gs_toy_optimized <- gs_toy
idx <- match(
  gs_nodes(gs_toy_optimized)$name,
  rownames(result$layout)
)

stopifnot(!anyNA(idx))

gs_toy_optimized$x <- result$layout[idx, "x"]
gs_toy_optimized$y <- result$layout[idx, "y"]

p4<-ggplot(gs_toy_optimized) +
  geom_edgespace(aes(colour = name1,linewidth=log(weight)),curve = 0,) +
  geom_nodespace(aes(label = name,size = freq,fill = name), label_size = 3,label_fontface = "bold") +
  scale_size_continuous(range = c(5, 15),name = "log(Number of cells)") +
  scale_linewidth_continuous(range = c(0.3, 4),name = "Pathway score") +
  scale_fill_manual(values = ct_pal, name = "Cell type") +
  scale_colour_manual(values = ct_pal, guide= "none") +
  theme_gspace_coords(is_norm = TRUE)+
  labs(title = "Layout-free graph of \nSPP1 pathway cell-cell communication")
p4
p3 + p4
##############################################################
# Optimization with Davidson-Harel algorithm using igraph
g <- gs_graph(gs_toy)

set.seed(123)

new_layout <- layout_components(
  g,
  layout = layout_with_dh,
  maxiter = 20,
  fineiter = 20,
  weight.node.dist = 1,
  weight.border = 0.1,
  weight.edge.lengths = 0.1,
  weight.edge.crossings = 1,
  weight.node.edge.dist = 5
)
# Updating the GraphSpace object
# Center the layout
center <- (
  apply(new_layout, 2, max) +
    apply(new_layout, 2, min)
) / 2

new_layout <- sweep(new_layout, 2, center, "-")

# Normalize while preserving the aspect ratio
span <- max(apply(new_layout, 2, function(x) diff(range(x))))

new_layout <- 0.5 + 0.8 * new_layout / span

# Identify nodes
rownames(new_layout) <- V(g)$name
colnames(new_layout) <- c("x", "y")

# Update GraphSpace
gs_toy_dh <- gs_toy

gs_coords(gs_toy_dh) <- new_layout

p5<-ggplot(gs_toy_dh) +
  geom_edgespace(aes(colour = name1,linewidth=log(weight)),curve = 0,) +
  geom_nodespace(aes(label = name,size = freq,fill = name), label_size = 3,label_fontface = "bold") +
  scale_size_continuous(range = c(5, 15),name = "log(Number of cells)") +
  scale_linewidth_continuous(range = c(0.3, 4),name = "Pathway score") +
  scale_fill_manual(values = ct_pal, name = "Cell type") +
  scale_colour_manual(values = ct_pal, guide= "none") +
  theme_gspace_coords(is_norm = TRUE)+
  labs(title = "Davidson-Harel optimization of \nSPP1 pathway cell-cell communication")
p5

figure <- 
  p3 + p4 + p5 + 
  plot_layout(guides = "collect") &
  theme(legend.position = "bottom",legend.box = "horizontal")

ggsave("images/CCC/CCC_celltypes.png",figure,
       height = 7,width = 21,units = "in",dpi = 120)
