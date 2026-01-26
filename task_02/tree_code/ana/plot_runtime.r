library(ggplot2)


data <- read.csv("./task_02/tree_code/ana/runtimes.csv", sep="", header=TRUE)
data$n_nodes <- data$n_nodes/data$n_nodes[1]
data$t_force <- data$t_force/data$t_force[1]


ideal <- data.frame(x=data$n, o1=data$n/data$n[1], o2=data$n^2/data$n[1]^2*data$n_nodes[1], olog=data$n*(log(data$n)/log(8))/(data$n[1]*log(data$n[1])/log(8)))

ggplot() +
    geom_line(data, mapping=aes(x=n,y=n_nodes, color="Measurements")) +
    geom_point(data,mapping= aes(x=n,y=n_nodes)) +
    geom_line(ideal, mapping=aes(x=x, y=o2, color="O(n²)")) +
    geom_line(ideal, mapping=aes(x=x, y=olog, color="O(nlog(n))")) +
    scale_x_continuous(trans="log2") +
    scale_y_continuous(trans="log2")


ggplot() +
    geom_line(data, mapping=aes(x=n,y=t_force, color="Runtime")) +
    geom_point(data,mapping= aes(x=n,y=t_force)) +
    geom_line(data, mapping=aes(x=n,y=n_nodes, color="Number of nodes")) +
    geom_point(data,mapping= aes(x=n,y=n_nodes)) +
    geom_line(ideal, mapping=aes(x=x, y=o2, color="O(n²)")) +
    geom_line(ideal, mapping=aes(x=x, y=o1, color="O(n)")) +
    geom_line(ideal, mapping=aes(x=x, y=olog, color="O(nlog(n))")) +
    scale_x_continuous(trans="log2") +
    scale_y_continuous(trans="log2")
