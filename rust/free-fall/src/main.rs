use aberth::aberth;

use plotters::{prelude::*, style::full_palette::ORANGE};


fn graficar(x: &Vec<f32>, y: &Vec<f32>, filename: &str, color: &RGBColor) -> Result<(), Box<dyn std::error::Error>> {
    let root = BitMapBackend::new(filename, (800, 600)).into_drawing_area();
    root.fill(&WHITE)?;

    let x_min = *x.iter().min_by(|a, b| a.partial_cmp(b).unwrap()).unwrap();
    let x_max = *x.iter().max_by(|a, b| a.partial_cmp(b).unwrap()).unwrap();
    let y_min = *y.iter().min_by(|a, b| a.partial_cmp(b).unwrap()).unwrap();
    let y_max = *y.iter().max_by(|a, b| a.partial_cmp(b).unwrap()).unwrap();

    let mut chart = ChartBuilder::on(&root)
        .caption("Posición vs Tiempo", ("sans-serif", 30))
        .margin(10)
        .x_label_area_size(40)
        .y_label_area_size(40)
        .build_cartesian_2d(x_min..x_max, y_min..y_max)?;

    chart.configure_mesh().draw()?;

    chart.draw_series(LineSeries::new(
        x.iter().zip(y.iter()).map(|(&x, &y)| (x, y)),
        color,
    ))?;

    Ok(())
}

struct Experimento{
    z0: f32,
    w0: f32,
    g: f32,
    dominio: Vec<f32>,
    rango: Vec<f32>
}

impl  Experimento {
    
    fn tiempo_final (&self)-> f32{

        // P = (z0,w0,g)

        let ecuacion = [self.z0,self.w0, 0.5*self.g]; //z0 + w0t+g*t^2

        let roots = aberth(&ecuacion, 100, 0.0001);

        if &roots[0].re > &roots[1].re{

            roots[0].re
        } else {
            roots[1].re
        }

    }

    fn posicion(&mut self, tf: f32, dt: f32){
        // Llenamos dominio
        self.dominio.clear();
        self.rango.clear();

        let mut t = 0.0;
        while t <= tf {
            self.dominio.push(t);
            t += dt;
        }

        // Llenamos rango con la ecuación
        for &ti in &self.dominio {
            let z = self.z0 + self.w0 * ti + 0.5 * self.g * ti * ti;
            self.rango.push(z);
        }
    }

        
}





fn main()-> Result<(), Box<dyn std::error::Error>> {



    let mut e01 = Experimento{z0: 0.4077, w0: -2.0, g: -9.81, dominio: Vec::new(), rango: Vec::new()};
    let e01_tf = e01.tiempo_final();

    let mut e02= Experimento{z0:1.6308, w0: -4.0, g: -9.81, dominio: Vec::new(), rango: Vec::new()};
    let e02_tf = e02.tiempo_final();

    let mut e03=Experimento{z0:2.0,w0: -1.83,g: -1.674, dominio: Vec::new(), rango: Vec::new()};
    let e03_tf = e03.tiempo_final();

    e01.posicion(e01_tf, 0.01);
    e02.posicion(e02_tf, 0.01);
    e03.posicion(e03_tf,0.01);

    
    graficar(&e01.dominio, &e01.rango, "E1.png", &RED)?;
    graficar(&e02.dominio, &e02.rango, "E2.png", &BLUE)?;
    graficar(&e03.dominio, &e03.rango, "E3.png", &ORANGE)?;

    print!("imagen guardada");

    Ok(())

    

}