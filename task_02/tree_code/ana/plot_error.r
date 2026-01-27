library(ggplot2)


data <- read.csv("./task_02/tree_code/ana/error.csv", sep="", header=TRUE)


ideal <- data.frame(x=data$admis, opt=10*data$admis^(3.5))


ggplot() +
    geom_line(data, mapping=aes(x=admis,y=rmse, color="RMSE")) +
    geom_point(data,mapping= aes(x=admis,y=rmse)) +
    geom_line(ideal, mapping=aes(x=x, y=opt, color="O(n³⁵)")) +
    scale_x_continuous(trans="log2") +
    scale_y_continuous(trans="log2")
