#pragma once
#include <Eigen/Core>



template <typename T>
struct Stack {
  T* data;
  int last = 0;
  Stack(int n) {
    data = new T[n];
  }

  T pop() {
    --last;
    return *(data+last);
  }

  void push(T val) {
    *(data+last) = val;
    ++last;
  }

  int size() {
    return last;
  }

  ~Stack() {
    delete[] data;
  }
};

template<typename T>
struct Node {
  // We have 8 potential children, if a child is nullptr it means it does not exist.
  int children[8];

  // Additionally we store some information which we then need later on.
  Eigen::Vector3<T> com; // Center of mass.
  T m_tot; // The total mass of this.
  T diam; // The diameter of the box, we need this in order to figure out if we can use this as approx.
};

template <typename T>
struct Nodes {
  std::vector<int> children[8];
  
  std::vector<T> com_x;
  std::vector<T> com_y;
  std::vector<T> com_z;

  std::vector<T> m_tot;
  std::vector<T> diam;
};


template<typename T>
class Tree {
  private:

  void buildTree(
    Nodes<T>& nodes,
    const Eigen::Matrix<T,3,Eigen::Dynamic>& positions, 
    const Eigen::Vector<T,Eigen::Dynamic>& masses,
    const std::vector<int>& indices);

  T get_softening(const Eigen::Matrix<T,3,Eigen::Dynamic>& positions);

  public:
  // Constructor takes sequence of points and generates the tree
  Tree(const Eigen::Matrix<T,3,Eigen::Dynamic>& positions, const Eigen::Vector<T,Eigen::Dynamic>& masses);

  /**
   * This function will go though the tree and return the force that is acting on a particle.
   * 
   * @note We have to think about how we handle that we do not calculate self interactions.
   * Could add some index of the particle, or easier just check distance and if too small then do not caluclate.
   *
   * @tparam F Functional with signature bool(T,T) 
   * 
   * @param particle_position Position of the particle for which we want to calculate the force.
   * @param particle_mass The mass of this particle for which we want to do the calculations
   * @param admissibilty_condition A functional which takes as input the diameter of a box and its
   * distance and returns if the adimissibily condition is meat or not.
   */
  template<typename F>
  Eigen::Vector3<T> GetForceOnParticle(const Eigen::Vector3<T>& particle_position, T particle_mass, F admissibility_condition, int* count);
  
  
  template<typename F>
  Eigen::Vector3<T> helper(int node, int d, const Eigen::Vector3<T>& particle_position, T particle_mass, F admissibility_condition, int* count);
  

  void exchange(int rank);
  
  int walk() {
    std::vector<int> stack;
    std::vector<int> d;
    stack.push_back(0);
    d.push_back(0);
    int max_d = 0;
    while (stack.size()) {
      // The node we are looking at
      int current = stack.back();
      stack.pop_back();

      int cur_d = d.back();
      d.pop_back();

      //std::cout << current << "[" << root_.diam[current] << "]\n";
      

      // Figure out if we can take this or have to go deeper
      
      // Cannot take it therefore we will add all its children to the stack
      for (int i = 7; i >= 0; --i) {
        int child = root_.children[i][current];
        // The child only exists if it is not a nullptr.
        if (child >= 0) {
          //std::cout << current << "-->" << child << "\n";
          stack.push_back(child);
          d.push_back(cur_d+1);
          if (cur_d + 1 > max_d) {
            max_d = cur_d + 1;
          }
        }
      }

    }

    return max_d;
  }

  template<typename F>
  void gravityTreeSolver(const Eigen::Vector3<T>& particle_position, const Eigen::Vector3<T>& particle_velocity, T particle_mass, F admissibility_condition, int* count);

  private:
  //std::vector<Node<T>> root_;
  Nodes<T> root_;

  int num_particles;
  T softening_param_;
};